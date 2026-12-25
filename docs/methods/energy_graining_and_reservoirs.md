# Energy graining, Boltzmann weights, and low-energy reservoirs

## Canonical grain convention

All wells use one absolute cell grid and one absolute grain grid. For grain \(g\) containing \(n\) cells, the retained fine-cell data define

\[
F_g(T)=\frac1n\sum_{c\in g}\rho_c\exp\!\left(-\frac{E_c}{kT}\right),
\qquad
\Phi_g(T)=\frac1n\sum_{c\in g}\frac{W_c^\ddagger}{h}\exp\!\left(-\frac{E_c}{kT}\right).
\]

The integrated equilibrium weight is \(dE\,F_g\); the common factor \(dE\) cancels in equilibrium ratios. Absolute cell energies are used, including the half-cell convention of even-sized grains and zero cells below the first counted cell.

The effective reaction rate used by the operator is

\[
k_g(T)=\frac{\Phi_g(T)}{F_g(T)}.
\]

Thus \(F_gk_g=\Phi_g\). Forward and reverse isomerization channels built from the same transition-state cells have the same \(\Phi_g\), so

\[
F_{a,g}k_{a\to b,g}=F_{b,g}k_{b\to a,g}.
\]

Changing only the Boltzmann weights while retaining the old grain-averaged rates would violate this identity. The implementation therefore retains both density and transition-state cells and validates their averages against the legacy grain data.

`MessNetworkSettings::grain_weight_model` selects:

- `FineCellSums` (default): the equations above;
- `GrainCenter`: the legacy \(F_g=\rho_g\exp(-E_g/kT)\) and \(k_g=\langle W\rangle_g/(h\langle\rho\rangle_g)\) convention for A/B comparisons.

Manually constructed networks without fine-cell data remain on the legacy convention. Mixing fine-cell densities with missing channel data is rejected. Every channel grid must exactly match its density grid in cell width and cells per grain; different first cells remain valid for threshold-limited channels. These checks apply both to network validation and to the public rate/flux methods. A positive finite logarithmic rate whose exponential underflows to zero is an error, not a closed channel; an exactly zero transition-state channel remains valid.

## One numerical path

At each temperature, operator assembly precomputes the canonical log weights and effective rates once. The same values are used for:

- exponential-down and stepladder detailed-balance ratios;
- reservoir weights and activation;
- reactive and isomerization operator entries;
- steady-state observables and direct/prepared time integration;
- thermal eigenanalysis, high-pressure averages, and CSE exit rates.

Thermal entrance sources use \(\log \Phi_g\) directly, avoiding a centered-energy approximation and an unstable zero-rate/zero-weight reconstruction. Thermal well and prepared distributions use the same canonical weights.

## Automatic reservoir validity

For exponential-down normalization, let \(m\) be the number of candidate reservoir grains, indexed \(0,\ldots,m-1\). Automatic lumping is accepted only when all of the following hold:

1. \(m\geq2\). A one-grain lump has no intra-reservoir equilibration and can require more than one collision's available outgoing probability.
2. No included grain has a positive rate in any channel. This includes tunneling-open grains below the classical threshold.
3. If the lowest classical threshold is grain \(t\), then \(m\leq t\). Thus \(m>t\) is rejected because the threshold or a higher reactive grain is included. The boundary \(m=t\) leaves grains \(0,\ldots,t-1\) below threshold but has zero margin and produces a warning.
4. No open fragment channel in another well can place positive probability in the included grains. Detailed balance constructs the reverse association after the local channel check, so without this network-wide rule it would add a positive reactive loss from the target reservoir even when that well has no explicit open channel there.

An energy-independent pseudo-first-order sink is allowed because it acts identically on every grain and does not distort the within-reservoir Boltzmann distribution. A reservoir margin below `RESERVOIR_MARGIN_WARNING_KT` (3 \(kT\)) remains a warning. Invalid candidates return an error with refinement guidance; probabilities are never clamped or silently renormalized to force acceptance.

Closed networks remain valid for operator assembly and conservation tests. Exit reachability is required only for thermal/CSE decay-rate calculations.

## Regression evidence

The Stage-1 tests cover:

- direct absolute-cell log-sum-exp references, partial grains, exact-zero channels, and extreme scales;
- checked extreme grain/cell indices and coverage, with errors instead of index wrapping or panics;
- density/channel grid mismatch rejection through validation and every public rate/flux entry point;
- positive-rate and reverse-fragment-association underflow rejection, while exact-zero channels remain closed;
- legacy-wrapper equivalence and non-centered weighted-kernel detailed balance;
- a weighted exponential-down case where the reservoir changes from 19 to 21 grains;
- two wells with different within-grain density shapes, direct forward/reverse flux references, and operator symmetrization;
- exact partition-weight and reaction-flux conservation under odd and even grain regrouping;
- convergence of the legacy grain-center approximation under odd-grid refinement;
- rejection of threshold-inclusive, channel-open, one-grain, and implicit reverse-fragment-reactive reservoirs;
- fragment operator detailed balance on a resolved fixture, plus rejection of a target with no explicit local channels but positive reverse association;
- deck-level refusal of unresolved one-grain, tunneling-open, and implicit reverse-fragment reservoirs, with resolved classical and lumped-state fixtures.

Stage-1 verification (before the later CSE additions) used the constrained release all-target command with four CPU cores and an 8 GiB memory ceiling: **520 passed, 0 failed** (442 library in 146.79 s, 76 binary, and 2 deck-example tests; all other example targets also built and ran successfully). Later Stage-2 and Stage-3 totals are recorded in `docs/cse_validity_fixes.md` and `docs/validation_provenance_fixes.md`, respectively. These tests verify implementation identities and regression behavior, not external predictive validation.

## Remaining limits

- Fine-cell summation is a more consistent graining convention, not by itself proof of predictive accuracy. Stored historical comparisons must be rerun with recorded code/grid provenance before making new validation claims.
- Fragment energy-partition kernels still use their existing grain-center excess-energy convention. Their convergence must be checked separately; algebraic reverse-rate symmetrization is not a substitute for that check.
- Lumped one-state reactants retain their specialized partner-weight convention.
- Automatic reservoir rejection can make an existing deck fail. Refine or revise the common energy grid/collision model, or use an explicitly justified non-automatic treatment; do not bypass the guard by clamping probabilities.
