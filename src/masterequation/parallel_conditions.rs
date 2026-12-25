//! Parallel evaluation of a run over its conditions (T, p) with rayon.
//!
//! Every condition is an independent master equation: its own operator, factorization and solution. The
//! conditions are therefore computed concurrently on a local thread pool (`ConditionPool`), and the results
//! are returned in the order of the grid (temperatures outer, pressures inner), so that the output does not
//! depend on the number of threads.
//!
//! Thread count: the `threads` argument if given, otherwise the environment variable RAYON_NUM_THREADS,
//! otherwise the number of logical cores (rayon's default).

use rayon::prelude::*;

/// Plan fixed batches before starting work. The index is the temperature-outer/pressure-inner grid position.
fn plan_condition_batches(
    threads: usize,
    temperatures: &[f64],
    pressures: &[f64],
    estimate_bytes: &dyn Fn(f64, f64) -> usize,
    max_in_flight_bytes: usize,
) -> Result<Vec<Vec<(usize, f64, f64)>>, String> {
    if max_in_flight_bytes == 0 {
        return Err("ConditionPool: the result-byte budget must be at least 1.".into());
    }
    let mut batches: Vec<Vec<(usize, f64, f64)>> = Vec::new();
    let mut batch = Vec::new();
    let mut batch_bytes = 0usize;
    let mut index = 0usize;
    for &t in temperatures {
        for &p in pressures {
            let bytes = estimate_bytes(t, p);
            if bytes > max_in_flight_bytes {
                return Err(format!(
                    "ConditionPool: T = {t} K, p = {p} Torr has an estimated result size of {bytes} bytes, exceeding the {max_in_flight_bytes}-byte in-flight budget"
                ));
            }
            // `batch_bytes <= max_in_flight_bytes` is an invariant, so this subtraction and the
            // following addition cannot overflow (unlike a saturating sum, which can hide over-budget batches).
            let over_budget = bytes > max_in_flight_bytes - batch_bytes;
            if !batch.is_empty() && (batch.len() >= threads || over_budget) {
                batches.push(batch);
                batch = Vec::new();
                batch_bytes = 0;
            }
            batch_bytes += bytes;
            batch.push((index, t, p));
            index = index
                .checked_add(1)
                .ok_or("ConditionPool: the condition-grid index overflowed.")?;
        }
    }
    if !batch.is_empty() {
        batches.push(batch);
    }
    Ok(batches)
}

/// A thread pool for the conditions of a run.
pub struct ConditionPool {
    pool: rayon::ThreadPool,
}

impl ConditionPool {
    /// Pool with `threads` workers (None: RAYON_NUM_THREADS, otherwise the number of logical cores).
    pub fn new(threads: Option<usize>) -> Result<Self, String> {
        if threads == Some(0) {
            return Err("ConditionPool: the number of threads must be at least 1.".into());
        }
        // num_threads(0) is rayon's default: RAYON_NUM_THREADS, otherwise the number of logical cores.
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads.unwrap_or(0))
            .build()
            .map_err(|e| format!("ConditionPool: {e}"))?;
        Ok(Self { pool })
    }

    /// Number of worker threads.
    pub fn threads(&self) -> usize {
        self.pool.current_num_threads()
    }

    /// `f(T, p)` for every condition of the grid, evaluated in parallel; results in grid order
    /// (temperatures outer, pressures inner). This compatibility wrapper retains every result; use
    /// `try_for_each_condition_with_result_budget` to release each result after consuming it.
    pub fn map_conditions<R: Send>(
        &self,
        temperatures: &[f64],
        pressures: &[f64],
        f: impl Fn(f64, f64) -> R + Sync + Send,
    ) -> Vec<R> {
        let mut results = Vec::new();
        self.try_for_each_condition_with_result_budget(
            temperatures,
            pressures,
            f,
            |_, _| 0,
            usize::MAX,
            |result| {
                results.push(result);
                Ok(())
            },
        )
        .unwrap_or_else(|error| unreachable!("the unbounded compatibility wrapper failed: {error}"));
        results
    }

    /// Evaluate conditions in fixed batches and consume each result in grid order before starting the next batch.
    ///
    /// `estimate_bytes(T, p)` is the caller's conservative estimate of the **result** allocation, not total solver
    /// workspace. A batch contains at most `self.threads()` conditions and at most `max_in_flight_bytes` estimated
    /// result bytes. Thus result retention is byte-bounded while worker count separately bounds concurrent workspaces.
    /// This is not a hard process-memory limit. A single condition whose estimate exceeds the budget is rejected before
    /// any condition starts; split its result or raise the budget explicitly. All batches are planned before the first
    /// call to `f`. If `consume` fails, later batches are not started and the error is returned unchanged.
    pub fn try_for_each_condition_with_result_budget<R: Send>(
        &self,
        temperatures: &[f64],
        pressures: &[f64],
        f: impl Fn(f64, f64) -> R + Sync + Send,
        estimate_bytes: impl Fn(f64, f64) -> usize + Sync + Send,
        max_in_flight_bytes: usize,
        mut consume: impl FnMut(R) -> Result<(), String>,
    ) -> Result<(), String> {
        let batches = plan_condition_batches(
            self.threads(),
            temperatures,
            pressures,
            &estimate_bytes,
            max_in_flight_bytes,
        )?;
        for batch in batches {
            // Indexed collection preserves grid order within the batch, independently of completion order.
            let results: Vec<R> = self.pool.install(|| {
                batch
                    .par_iter()
                    .map(|&(_, t, p)| f(t, p))
                    .collect()
            });
            for result in results {
                consume(result)?;
            }
        }
        Ok(())
    }

    /// Completion-order variant for large results that are formatted into per-condition spools.
    ///
    /// Batches have the same byte bounds as [`Self::try_for_each_condition_with_result_budget`], but each
    /// result is offered to `consume(grid_index, result)` as soon as a producer finishes it instead of
    /// collecting the whole batch first. The caller uses `grid_index` to replay output in grid order.
    /// Consumption runs on the calling thread, never on a pool worker, and at most `self.threads() - 1`
    /// producers run concurrently; solver plus formatter CPU concurrency therefore stays within
    /// `self.threads()`. A one-worker pool (or a one-condition batch) is evaluated inline. Outstanding
    /// result allocations, including the result currently being consumed, remain within the planned batch's
    /// estimated-byte bound. Solver workspaces are separate and bounded by the producer count. If `consume`
    /// fails, no later batch starts and its error is returned unchanged after current producers stop.
    /// As with Rayon's other parallel iterators, a producer panic is propagated and takes precedence over
    /// a simultaneous consumer error.
    pub fn try_for_each_condition_completion_with_result_budget<R: Send>(
        &self,
        temperatures: &[f64],
        pressures: &[f64],
        f: impl Fn(f64, f64) -> R + Sync + Send,
        estimate_bytes: impl Fn(f64, f64) -> usize + Sync + Send,
        max_in_flight_bytes: usize,
        mut consume: impl FnMut(usize, R) -> Result<(), String> + Send,
    ) -> Result<(), String> {
        let batches = plan_condition_batches(
            self.threads(),
            temperatures,
            pressures,
            &estimate_bytes,
            max_in_flight_bytes,
        )?;
        for batch in batches {
            if self.threads() == 1 || batch.len() == 1 {
                for (index, t, p) in batch {
                    consume(index, f(t, p))?;
                }
                continue;
            }
            let producer_count = (self.threads() - 1).min(batch.len());
            let next = std::sync::atomic::AtomicUsize::new(0);
            let mut consumer_error = None;
            std::thread::scope(|scope| {
                let (sender, receiver) = std::sync::mpsc::channel::<(usize, R)>();
                let producer_sender = sender.clone();
                let next = &next;
                let batch = &batch;
                let f = &f;
                let coordinator = scope.spawn(move || {
                    self.pool.install(|| {
                        rayon::scope(|scope| {
                            for _ in 0..producer_count {
                                let sender = producer_sender.clone();
                                scope.spawn(move |_| loop {
                                    let position = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                                    if position >= batch.len() {
                                        break;
                                    }
                                    let (index, t, p) = batch[position];
                                    let result = f(t, p);
                                    // A stopped consumer drops the receiver; this producer then winds down.
                                    if sender.send((index, result)).is_err() {
                                        break;
                                    }
                                });
                            }
                        });
                    });
                });
                drop(sender);
                while let Ok((index, result)) = receiver.recv() {
                    if let Err(error) = consume(index, result) {
                        consumer_error = Some(error);
                        break;
                    }
                }
                drop(receiver);
                if let Err(payload) = coordinator.join() {
                    std::panic::resume_unwind(payload);
                }
            });
            if let Some(error) = consumer_error {
                return Err(error);
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_pool_has_the_requested_number_of_threads() {
        assert_eq!(ConditionPool::new(Some(2)).unwrap().threads(), 2);
        assert_eq!(ConditionPool::new(Some(1)).unwrap().threads(), 1);
        assert!(ConditionPool::new(Some(0)).is_err());
    }

    #[test]
    fn results_come_in_grid_order_whatever_the_order_of_completion() {
        let pool = ConditionPool::new(Some(3)).unwrap();
        // Later conditions finish first (shorter work), so completion order differs from grid order.
        let out = pool.map_conditions(&[100.0, 200.0, 300.0], &[1.0, 10.0], |t, p| {
            std::thread::sleep(std::time::Duration::from_millis((1000.0 / t) as u64));
            (t, p)
        });
        assert_eq!(
            out,
            vec![
                (100.0, 1.0),
                (100.0, 10.0),
                (200.0, 1.0),
                (200.0, 10.0),
                (300.0, 1.0),
                (300.0, 10.0)
            ]
        );
    }

    #[test]
    fn parallel_master_equations_equal_the_sequential_ones() {
        use crate::masterequation::chemical_activation_driver::{
            run_chemical_activation, ChemicalActivationRun, SourceSpecification,
        };
        use crate::masterequation::chemical_activation_network::{
            AbsorbingBarrier, ChemicalActivationOptions, CollisionModel, SteadyState,
        };
        use crate::masterequation::chemical_activation_operator::tests::two_well_network;
        use crate::masterequation::chemical_activation_steady_state::LinearSolver;
        let network = two_well_network();
        let run = |t: f64, p: f64| ChemicalActivationRun {
            temperatures_kelvin: vec![t],
            pressures_torr: vec![p],
            options: ChemicalActivationOptions {
                collision_model: CollisionModel::ExponentialDown {
                    cutoff_in_mean_down: 10.0,
                },
                steady_state: SteadyState::Intermediate {
                    barrier: AbsorbingBarrier::default(),
                },
            },
            solver: LinearSolver::BandedCholesky,
            source: SourceSpecification::Fixed(
                network
                    .wells
                    .iter()
                    .map(|w| {
                        let mut f = vec![0.0; w.grain_count()];
                        f[w.grain_count() - 1] = 1.0;
                        f
                    })
                    .collect(),
            ),
            tolerance: 1e-8,
        };
        let temperatures = [250.0, 300.0];
        let pressures = [10.0, 100.0, 760.0];
        let pool = ConditionPool::new(Some(3)).unwrap();
        let parallel = pool.map_conditions(&temperatures, &pressures, |t, p| {
            run_chemical_activation(&network, &run(t, p))
                .unwrap()
                .remove(0)
        });
        let mut k = 0;
        for &t in &temperatures {
            for &p in &pressures {
                let sequential = run_chemical_activation(&network, &run(t, p))
                    .unwrap()
                    .remove(0);
                assert_eq!(parallel[k].conditions.temperature_kelvin, t);
                assert_eq!(parallel[k].conditions.pressure_torr, p);
                for (a, b) in parallel[k]
                    .result
                    .channels
                    .iter()
                    .zip(&sequential.result.channels)
                {
                    assert_eq!(
                        a.flux.to_bits(),
                        b.flux.to_bits(),
                        "bitwise identical at {t} K, {p} Torr"
                    );
                }
                k += 1;
            }
        }
    }

    #[test]
    fn result_budget_bounds_retention_and_preserves_grid_order() {
        use std::sync::atomic::{AtomicUsize, Ordering};
        let pool = ConditionPool::new(Some(3)).unwrap();
        let in_flight = AtomicUsize::new(0);
        let peak = AtomicUsize::new(0);
        let mut out = Vec::new();
        pool.try_for_each_condition_with_result_budget(
            &[100.0, 200.0],
            &[1.0, 10.0, 100.0],
            |t, p| {
                let previous = in_flight.fetch_add(100, Ordering::SeqCst);
                peak.fetch_max(previous + 100, Ordering::SeqCst);
                (t, p)
            },
            |_, _| 100,
            250,
            |result| {
                out.push(result);
                in_flight.fetch_sub(100, Ordering::SeqCst);
                Ok(())
            },
        )
        .unwrap();
        assert_eq!(peak.load(Ordering::SeqCst), 200);
        assert_eq!(in_flight.load(Ordering::SeqCst), 0);
        assert_eq!(
            out,
            vec![
                (100.0, 1.0),
                (100.0, 10.0),
                (100.0, 100.0),
                (200.0, 1.0),
                (200.0, 10.0),
                (200.0, 100.0),
            ]
        );
    }

    #[test]
    fn result_budget_rejects_oversize_conditions_before_starting_work() {
        use std::sync::atomic::{AtomicUsize, Ordering};
        let pool = ConditionPool::new(Some(2)).unwrap();
        let calls = AtomicUsize::new(0);
        let error = pool
            .try_for_each_condition_with_result_budget(
                &[100.0, 200.0],
                &[1.0, 10.0],
                |t, p| {
                    calls.fetch_add(1, Ordering::SeqCst);
                    (t, p)
                },
                |_, _| 100,
                99,
                |_| Ok(()),
            )
            .unwrap_err();
        assert!(error.contains("exceeding"), "{error}");
        assert_eq!(calls.load(Ordering::SeqCst), 0);
        assert!(pool
            .try_for_each_condition_with_result_budget(
                &[100.0],
                &[1.0],
                |_, _| calls.fetch_add(1, Ordering::SeqCst),
                |_, _| 0,
                0,
                |_| Ok(()),
            )
            .is_err());
        assert_eq!(calls.load(Ordering::SeqCst), 0);
    }

    #[test]
    fn result_budget_consumer_error_stops_later_batches() {
        use std::sync::atomic::{AtomicUsize, Ordering};
        let pool = ConditionPool::new(Some(2)).unwrap();
        let calls = AtomicUsize::new(0);
        let mut seen = Vec::new();
        let error = pool
            .try_for_each_condition_with_result_budget(
                &[100.0, 200.0, 300.0],
                &[1.0, 10.0],
                |t, p| {
                    calls.fetch_add(1, Ordering::SeqCst);
                    (t, p)
                },
                |_, _| 100,
                100,
                |result| {
                    seen.push(result);
                    if seen.len() == 3 {
                        Err("stop".into())
                    } else {
                        Ok(())
                    }
                },
            )
            .unwrap_err();
        assert_eq!(error, "stop");
        assert_eq!(calls.load(Ordering::SeqCst), 3);
        assert_eq!(seen, [(100.0, 1.0), (100.0, 10.0), (200.0, 1.0)]);
    }

    #[test]
    fn completion_budget_consumes_before_the_whole_batch_finishes() {
        use std::sync::{Condvar, Mutex};
        use std::time::Duration;

        let pool = ConditionPool::new(Some(3)).unwrap();
        let released = Mutex::new(false);
        let release = Condvar::new();
        let mut seen = Vec::new();
        pool.try_for_each_condition_completion_with_result_budget(
            &[100.0, 200.0],
            &[1.0],
            |t, _| {
                if t == 100.0 {
                    // This condition can finish only after the later condition has been consumed. Collecting
                    // the batch first would time out here instead of streaming the later result.
                    let guard = released.lock().unwrap();
                    let (guard, _) = release
                        .wait_timeout_while(guard, Duration::from_secs(5), |released| !*released)
                        .unwrap();
                    *guard
                } else {
                    true
                }
            },
            |_, _| 100,
            200,
            |index, was_released| {
                if index == 1 {
                    *released.lock().unwrap() = true;
                    release.notify_all();
                } else {
                    assert!(was_released, "the first condition finished before the later result was consumed");
                }
                seen.push(index);
                Ok(())
            },
        )
        .unwrap();
        seen.sort_unstable();
        assert_eq!(seen, [0, 1]);
    }

    #[test]
    fn completion_budget_preserves_indices_byte_bounds_and_error_cancellation() {
        use std::sync::atomic::{AtomicUsize, Ordering};

        let pool = ConditionPool::new(Some(3)).unwrap();
        let in_flight = AtomicUsize::new(0);
        let peak = AtomicUsize::new(0);
        let mut seen = Vec::new();
        pool.try_for_each_condition_completion_with_result_budget(
            &[100.0, 200.0],
            &[1.0, 10.0, 100.0],
            |t, p| {
                let previous = in_flight.fetch_add(100, Ordering::SeqCst);
                peak.fetch_max(previous + 100, Ordering::SeqCst);
                (t, p)
            },
            |_, _| 100,
            200,
            |index, (t, p)| {
                let expected_t = if index < 3 { 100.0 } else { 200.0 };
                let expected_p = [1.0, 10.0, 100.0][index % 3];
                assert_eq!((t, p), (expected_t, expected_p));
                seen.push(index);
                in_flight.fetch_sub(100, Ordering::SeqCst);
                Ok(())
            },
        )
        .unwrap();
        assert!(peak.load(Ordering::SeqCst) <= 200);
        assert_eq!(in_flight.load(Ordering::SeqCst), 0);
        seen.sort_unstable();
        assert_eq!(seen, (0..6).collect::<Vec<_>>());

        let calls = AtomicUsize::new(0);
        let error = pool
            .try_for_each_condition_completion_with_result_budget(
                &[100.0, 200.0, 300.0],
                &[1.0, 10.0],
                |t, p| {
                    calls.fetch_add(1, Ordering::SeqCst);
                    (t, p)
                },
                |_, _| 100,
                200,
                |_, _| Err("stop".into()),
            )
            .unwrap_err();
        assert_eq!(error, "stop");
        assert!(calls.load(Ordering::SeqCst) <= 2, "a later batch was started");
    }

    #[test]
    fn completion_two_workers_cover_a_full_batch_without_blocking_the_pool_owner() {
        let pool = ConditionPool::new(Some(2)).unwrap();
        let mut seen = Vec::new();
        pool.try_for_each_condition_completion_with_result_budget(
            &[100.0, 200.0],
            &[1.0],
            |t, _| {
                if t == 100.0 {
                    std::thread::sleep(std::time::Duration::from_millis(20));
                }
                t
            },
            |_, _| 100,
            200,
            |index, _| {
                seen.push(index);
                Ok(())
            },
        )
        .unwrap();
        seen.sort_unstable();
        assert_eq!(seen, [0, 1]);
    }

    #[test]
    fn batch_planning_never_saturates_an_over_budget_sum() {
        let batches = plan_condition_batches(
            2,
            &[100.0, 200.0],
            &[1.0],
            &|_, _| usize::MAX,
            usize::MAX,
        )
        .unwrap();
        assert_eq!(batches.len(), 2);
        assert!(batches.iter().all(|batch| batch.len() == 1));
    }
}
