//! Schematic placement for branched and cyclic energy diagrams.
//! Input order is an identifier convention, not a physical coordinate.
//! Only a horizontal permutation is returned. Energies, channel endpoints
//! and the position of a named entrance relative to the network are fixed.

use super::{DeckSummary, Item};

/// Find a better ordering by repeatedly inserting one vertex at a new
/// position. Each pass accepts only strict improvements, with stable input
/// order breaking ties. The bound is for UI latency, not a convergence test
/// on the underlying chemistry. A named entrance is pinned in the first slot.
fn improve(order: &mut [usize], first: usize, score: impl Fn(&[usize]) -> f64) {
    let mut trial = order.to_vec();
    let mut best = score(order);
    for _ in 0..order.len() {
        let mut change = None;
        for i in first..order.len() {
            for j in first..order.len() {
                if i == j {
                    continue;
                }
                trial.copy_from_slice(order);
                if i < j {
                    trial[i..=j].rotate_left(1);
                } else {
                    trial[j..=i].rotate_right(1);
                }
                let candidate = score(&trial);
                if candidate + 1e-8 < best {
                    change = Some((i, j));
                    best = candidate;
                }
            }
        }
        let Some((i, j)) = change else { break };
        if i < j {
            order[i..=j].rotate_left(1);
        } else {
            order[j..=i].rotate_right(1);
        }
    }
}

/// Assign slots to endpoints first, then place each tight saddle between
/// its two endpoints. A purely kinetic connection contributes one link.
/// The final pass keeps saddles between the corresponding states and
/// penalizes long branches and links obscured by unrelated labels.
///
/// The bounded search serves typical multiwell networks. Very large or
/// incomplete inputs retain the original graph traversal, with *all*
/// objects present. The dimensionless penalty is independent of energy
/// zero, presentation units and DPI, and has no role in the kinetics.
pub(super) fn compact(d: &DeckSummary, chain: &mut [Item], entrance: Option<&str>) {
    const LIMIT: usize = 48;
    let n = chain.len();
    if d.wells.len() < 2 || n > LIMIT || n < 4 {
        return;
    }
    let initial = chain.to_vec();
    let mut states: Vec<_> = (0..n)
        .filter(|&i| !matches!(initial[i], Item::Barrier(_)))
        .collect();
    let mut channels = Vec::new();
    for (i, &item) in initial.iter().enumerate() {
        let Item::Barrier(k) = item else { continue };
        let b = &d.barriers[k];
        let endpoint = |name| states.iter().copied().find(|&j| initial[j].name(d) == name);
        let (Some(a), Some(b)) = (endpoint(b.left.as_str()), endpoint(b.right.as_str())) else {
            return;
        };
        if a == b {
            return;
        }
        channels.push((a, i, b));
    }
    let pinned = entrance.is_some_and(|s| s == initial[0].name(d));
    // When the entrance has a single partner, keep the first capture
    // step together. Otherwise a reactant can appear to feed an unrelated
    // well before its dashed link reaches the intended adduct.
    let first_step = pinned
        && channels
            .iter()
            .filter(|&&(a, _, b)| a == 0 || b == 0)
            .count()
            == 1;
    let slots = |sequence: &[usize]| {
        let mut pos = [0; LIMIT];
        for (x, &i) in sequence.iter().enumerate() {
            pos[i] = x;
        }
        pos
    };
    // Squared separation discourages one remote branch even if all the
    // others would be very short. Starting with states alone allows a
    // whole branch to change sides without first reversing its saddle.
    improve(
        &mut states,
        if first_step { 2 } else { usize::from(pinned) },
        |sequence| {
            let p = slots(sequence);
            channels
                .iter()
                .map(|&(a, _, b)| {
                    let span = p[a].abs_diff(p[b]) as f64;
                    span * span
                })
                .sum()
        },
    );
    let pos = slots(&states);
    let mut middle = [0; LIMIT];
    for &i in &states {
        middle[i] = 2 * pos[i];
    }
    let mut links = Vec::new();
    for &(a, ts, b) in &channels {
        middle[ts] = pos[a] + pos[b];
        if initial[ts].energy(d).is_some() {
            links.push((a, ts));
            links.push((ts, b));
        } else {
            links.push((a, b));
        }
    }
    let mut sequence: Vec<_> = (0..n).collect();
    sequence.sort_by_key(|&i| middle[i]);
    let energies = initial.iter().map(|x| x.energy(d)).collect::<Vec<_>>();
    let lo = energies
        .iter()
        .flatten()
        .copied()
        .fold(f64::INFINITY, f64::min);
    let hi = energies
        .iter()
        .flatten()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let range = (hi - lo).max(1e-9);
    // Keep dummy endpoints and loose barrier names in the topology,
    // without charging any horizontal space for a fictitious plateau.
    improve(
        &mut sequence,
        if first_step { 3 } else { usize::from(pinned) },
        |trial| {
            let pos = slots(trial);
            if channels
                .iter()
                .any(|&(a, t, b)| energies[t].is_some() && (pos[a] < pos[t]) == (pos[b] < pos[t]))
            {
                return f64::INFINITY;
            }
            let mut x = [0_usize; LIMIT];
            let mut next = 0;
            for &i in trial {
                x[i] = next;
                next += usize::from(energies[i].is_some());
            }
            let mut cost = 0.;
            for &(mut a, mut b) in &links {
                if pos[a] > pos[b] {
                    std::mem::swap(&mut a, &mut b);
                }
                let (Some(left), Some(right)) = (energies[a], energies[b]) else {
                    continue;
                };
                let span = (x[b] - x[a]) as f64;
                cost += (span - 1.).powi(2);
                for &i in &trial[pos[a] + 1..pos[b]] {
                    let Some(level) = energies[i] else { continue };
                    // Sample a monotone, endpoint-tangent interpolation. One
                    // label pair needs roughly a fifth of the natural y range.
                    // Its signed side is above a saddle, below a well or pair.
                    let t = (x[i] - x[a]) as f64 / span;
                    let path = left + (right - left) * t * t * (3. - 2. * t);
                    let side = if matches!(initial[i], Item::Barrier(_)) {
                        1.
                    } else {
                        -1.
                    };
                    let delta = side * (path - level) / range;
                    if (-0.04..0.24).contains(&delta) {
                        cost += 20. + 10. * (1. - delta.abs() / 0.24);
                    }
                }
            }
            cost
        },
    );
    for (target, index) in chain.iter_mut().zip(sequence) {
        *target = initial[index];
    }
}

#[cfg(test)]
mod tests {
    use super::super::{items, order, Example};
    use super::*;

    /// No TS in these cyclic systems should appear outside the two
    /// endpoint columns. Reproduce the layout independently of frame order.
    #[test]
    fn saddles_between_endpoints_for_branched_networks() {
        for &case in Example::ALL {
            let d = case.summary().unwrap();
            if d.wells.len() < 2 {
                continue;
            }
            let entrance = d.reactant.as_deref();
            let placed = order(&d, None, entrance);
            assert_eq!(placed, order(&d, None, entrance));
            assert_eq!(items(&d).len(), placed.len());
            if let Some(start) = entrance {
                assert_eq!(placed[0].name(&d), start);
                let mut exits = d
                    .barriers
                    .iter()
                    .filter(|b| b.left == start || b.right == start);
                if let (Some(b), None) = (exits.next(), exits.next()) {
                    assert_eq!(placed[1].name(&d), b.name, "{case:?}");
                    assert!(placed[2].name(&d) == b.left || placed[2].name(&d) == b.right);
                }
            }
            for (k, b) in d.barriers.iter().enumerate() {
                if Item::Barrier(k).energy(&d).is_none() {
                    continue;
                }
                let index = |name| {
                    placed
                        .iter()
                        .position(|&x| !matches!(x, Item::Barrier(_)) && x.name(&d) == name)
                        .unwrap()
                };
                let (a, b) = (index(b.left.as_str()), index(b.right.as_str()));
                let t = placed.iter().position(|x| *x == Item::Barrier(k)).unwrap();
                assert!(a.min(b) < t && t < a.max(b), "{case:?} {k} {placed:?}");
            }
        }
    }

    /// The bounded search must never truncate larger graphs. A disconnected
    /// species, a second reaction and a repeated endpoint each remain visible.
    #[test]
    fn graph_above_search_limit_still_contains_every_object() {
        let mut d = Example::CaseOne.summary().unwrap();
        for n in 0..65 {
            let mut w = d.wells[0].clone();
            w.name = format!("disconnected-{n}");
            d.wells.push(w);
        }
        let placed = order(&d, None, Some("R"));
        assert_eq!(placed.len(), items(&d).len());
        assert!(items(&d).iter().all(|i| placed.contains(i)));
    }
}
