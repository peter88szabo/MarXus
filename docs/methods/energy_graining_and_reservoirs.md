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

## Full-grid MESS exponential transfer

For an explicit comparison with the single-bath MESS exponential model, set the model inside `EnergyRelaxation` to `MessExponential`. The ordinary `Exponential` retains the back-substitution and reservoir validity rules above. Both use the same Lennard-Jones frequency and temperature-dependent transfer parameter. The choice of normalization changes the kinetic model. It must be reported with the result.

The unflagged MESS convention is implemented in `MasterEquation::Well::_set_kernel` in `src/libmess/mess.cc`. Reverse MESS's descending energy order to use the MarXus ascending grain indices. For an upper grain $h$ and lower grain $l$, let $d_{hl}=(h-l)\Delta E$ and $a_{hl}=\exp(-d_{hl}/\alpha)$. Express all three energies in cm⁻¹. Keep only $0<d_{hl}<c\alpha$, where $c$ is the dimensionless cutoff. The bandwidth includes the zero gap, so the largest positive index difference is $\lceil c\alpha/\Delta E\rceil-1$.

For canonical grain weights $F$ at the bath temperature, define

$$
D_h=1+\sum_{l<h} a_{hl}(1+F_h/F_l),\qquad
A_{l h}=\frac{a_{hl}}{D_h},\qquad
A_{h l}=A_{l h}\frac{F_h}{F_l}.
$$

Each unordered pair shares a denominator. The transition rate from source $j$ to destination $i$ is $\omega A_{ij}$ in s⁻¹. Both equilibrium fluxes are identical by construction. The loss operator for $\dot N=-J N+F_{\rm source}$ has off-diagonal entries $-\omega A_{ij}$ and diagonal entries $\omega\sum_{i\ne j} A_{ij}$. Thus its collision columns sum to zero before any chemical exits or intentional absorbing boundaries. Every bottom grain remains individually reactive in the final steady state.

The dimensionless outward sum for some sources exceeds one. To represent the generator using the existing probability interface, take a single frequency multiplier $s=\max(1,\max_j\sum_{i\ne j} A_{ij})$ for that well. Use $P_{ij}=A_{ij}/s$ off diagonal, set $P_{jj}$ to the remaining probability and assemble at $s\omega$. This cancels $s$ exactly in the generator. Normalize in log space and reject unrepresentable transition rates. The physical collision frequency reported by the model stays at $\omega$. No row-specific rescaling or projection of signed CSE rates is performed.

The Gamma comparisons use `EckartModel Mess` in the MarXus header, together with `TSTLevel E` inside each PST core, matching the original logs. The default transmission choice remains exact Eckart. A command-line setting overrides the deck default and an explicit barrier implementation still takes precedence. The older MESS source defaults to E while the newer one defaults to EJ. MarXus uses one common grain width for the scan, based on the lowest temperature and rounded to whole fine cells. The top uses the highest temperature. MESS can rebuild the grid at each bath. Matching the molecular model therefore does not imply digitwise agreement.

### Independent well sources

For final steady state, `ThermalFates On` is the default. It requests extra solves $J N_w=f_w$ for Boltzmann distributions $f_w$ in individual wells. `ThermalFates Off` or `--thermal-fates off` omits those additional right-hand sides. The entrance distribution, full operator, thermal eigenpair and all requested residual tests are unchanged. In the five-well Case 1 example the G3-only source fails the residual tolerance while all R-initiated product rows agree with the separate control. This setting neither repairs the independent G3 solve nor justifies reporting it.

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
