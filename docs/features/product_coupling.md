# Exit-product coupling of two master equations

[← README](../../README.md) · [Time integration](../methods/direct_time_integration.md) · [Final steady state](../methods/steady_state_olzmann.md)

**Status:** implemented in the Rust API and covered by focused numerical tests. **No new deck keywords or command-line options are currently provided.** Two different questions are supported:

| coupling | ME1 result used by ME2 | time dependence |
|---|---|---|
| steady quasi-coupling | the selected exit channel's steady reactive-event spectrum | a fixed, normalized source for a second steady-state solve at each matching `(T, p)` |
| transient one-way coupling | the instantaneous reactive-event flux and its mapped spectrum | direct integration of ME1 and ME2 together, with ME1 continuously feeding ME2 |

Both are **one-way**: ME2 does not feed back into ME1.

## 1. The exported spectrum is a reactive-event spectrum

For exit-product channel `P` of source well `W`, the exported grain-resolved quantity is

```math
q_{P,i} = k_P(E_i)\,N_{\mathrm{ss},i}, \qquad
\Phi_P = \sum_i q_{P,i}, \qquad
s_{P,i} = q_{P,i}/\Phi_P .
```

`flux_per_grain` stores $`q_{P,i}`$ per unit ME1 formation rate, and `yield_fraction` stores $`\Phi_P`$. Their sum is the same channel flux reported in `ChannelResult`. The normalized spectrum is obtained with `ReactiveEventSpectrum::normalized()`.

This is the energy distribution of **reactive events in the ME1 source well**. It is not, without an additional product energy-partitioning model, the final product internal-energy or relative-translational-energy distribution. In particular, `WellResult::distribution` is a normalized well population and is not a substitute for the rate-weighted spectrum $`k_P(E)N(E)`$.

`write_product_spectra_csv` writes the raw grain fluxes, integrated channel yield, grain energy above the source-well bottom, and normalized probability. A zero-flux channel has no normalized distribution: its CSV probability is blank and `normalized()` returns an error. The steady projection also rejects zero mapped feed rather than inventing a source shape.

## 2. PO14 shift/convolution mapping

`ProductCouplingStep` selects one ME1 exit channel and one ME2 receiving well. The mapping uses the same exothermic PO14 shift/convolution approximations as the existing consecutive-activation model (PO14 eqs. 10–13, pp. 236–237). It requires finite $`RE \leq 0`$ and an energy-independent reactive-cross-section approximation; it is not a general reaction-dynamics model.

For source grain `i`, define $`E_i=i\Delta E`$ above the ME1 source-well bottom. `source_ground_offset_cm1` is the explicit energy $`G_1`$ of that grain zero above the reactant ground state used to define $`RE`$. Zero reproduces the existing consecutive-activation energy reference. The mapper does not infer this reference from deck absolute-energy offsets.

The receiving energy before grain rounding is

```math
E' = -RE + G_1 + E_i + e_B .
```

- **Shift:** $`e_B=\langle E_B\rangle`$, supplied as `partner_mean_energy_cm1`. The target is source grain `i` plus the rounded value of $`(-RE+G_1+\langle E_B\rangle)/\Delta E`$.
- **Convolution:** the partner grain energies are retained explicitly. Thermal weights are proportional to $`\rho_B(E_\ell)\exp[-E_\ell/(k_BT)]`$, and the target is the rounded threshold $`(-RE+G_1)/\Delta E`$ plus source grain `i` plus partner grain $`\ell`$.

ME1 and ME2 must have the same grain width within a relative tolerance of $`10^{-12}`$. The code does not silently rebin or convert energy references. Fractional shifts and thresholds are rounded to the nearest receiving grain, as in the existing PO14 implementation.

### Explicit coefficient matrices used by the code

Write $`\Delta=\Delta E`$, and let $`\delta_{a,b}`$ be the Kronecker delta: one when $`a=b`$ and zero otherwise.

**Shift model.** Define the integer grain shift

```math
S=\operatorname{round}\!\left(\frac{-RE+G_1+\langle E_B\rangle}{\Delta}\right).
```

Every source grain moves rigidly by $`S`$ grains, so

```math
C_{ji}^{\mathrm{shift}}=\delta_{j,\,i+S}.
```

**Convolution model.** Define the integer threshold and the normalized partner probabilities on the supplied partner grid:

```math
H=\operatorname{round}\!\left(\frac{-RE+G_1}{\Delta}\right),
\qquad E_\ell=\ell\Delta,
```

```math
b_\ell=
\frac{\rho_B(E_\ell)\exp[-E_\ell/(k_BT)]}
{\sum_m\rho_B(E_m)\exp[-E_m/(k_BT)]},
\qquad \sum_\ell b_\ell=1 .
```

The code evaluates these weights with log-scaled normalization. Each source/partner pair contributes to target grain $`H+i+\ell`$, giving

```math
C_{ji}^{\mathrm{conv}}
=\sum_{\ell\ge0}b_\ell\,\delta_{j,\,H+i+\ell}.
```

Only targets inside the ME2 receiving grid are inserted into the sparse matrix. Significant mass falling outside that grid is rejected rather than silently renormalized away.

For raw input fluxes, the sparse map gives

```math
Q_j = \sum_i C_{ji}\,q_{P,i}, \qquad
\Phi_{\mathrm{feed}} = \sum_j Q_j .
```

Explicitly, the two models compute

```math
Q_j^{\mathrm{shift}}=
\begin{cases}
q_{P,\,j-S},&0\le j-S<n_1,\\
0,&\text{otherwise},
\end{cases}
```

where $`n_1`$ is the number of ME1 source grains, and

```math
Q_j^{\mathrm{conv}}
=\sum_{\substack{i,\ell\\H+i+\ell=j}}b_\ell\,q_{P,i}.
```

The normalized distribution used as the ME2 source, and the absolute ME2 formation rate, are therefore

```math
\boxed{f_j^{(2)}=\frac{Q_j}{\Phi_{\mathrm{feed}}}},
\qquad \sum_j f_j^{(2)}=1,
\qquad R_2=R_1\Phi_{\mathrm{feed}} .
```

`feed_yield` retains $`\Phi_{\mathrm{feed}}`$ before normalization. With no mapping loss, $`\Phi_{\mathrm{feed}}=\Phi_P`$; ME2 is solved with $`f_j^{(2)}`$ per unit ME2 formation and its extensive results are subsequently scaled by $`R_1\Phi_{\mathrm{feed}}`$.

Mapping is fail-closed:

- significant grid-truncation or mass loss is an error, not something hidden by renormalization;
- mass is checked both in scaled units and after restoring the physical flux units;
- every receiving-grain probability is compared before and after restoring units, preventing compensating underflow/rounding from changing the source shape while preserving total mass;
- nonfinite, negative, or unrepresentable absolute flux accounting is rejected;
- grain-index arithmetic is checked at its integer boundaries.

## 3. Steady quasi-coupling and absolute yields

`run_product_coupled_activation` performs the following steps at every ME1 `(T, p)`:

1. solve ME1 and export the selected spectrum with `run_chemical_activation_with_product_spectra`;
2. construct the sparse PO14 map and normalized fixed source with `project_product_spectrum`;
3. solve ME2 at the same temperature and pressure with that source;
4. return both condition results, the raw spectrum, the mapped raw fluxes, and `feed_yield` in `ProductCoupledSteadyCondition`.

ME2 is solved **per unit ME2 formation**. For actual ME1 formation rate $`R_1`$, the absolute rate of a final ME2 outcome `X` is

```math
R_{\mathrm{chain}}(X) = R_1\,\Phi_{\mathrm{feed}}\,Y_2(X\mid P),
```

where $`Y_2(X\mid P)`$ is ME2's conditional yield per unit ME2 formation. Per unit ME1 formation, the absolute chain yield is $`\Phi_{\mathrm{feed}}Y_2(X\mid P)`$, reducing to $`\Phi_PY_2(X\mid P)`$ when mapping is lossless.

Scale ME2 **extensive** populations, fluxes, and spectra by $`R_1\Phi_{\mathrm{feed}}`$. Do not scale its conditional yields or intensive rate coefficients. Replace the selected ME1 terminal channel by these scaled ME2 outcomes; do not also count that channel as an independent final product. Including an explicit unmapped remainder, the terminal balance per unit ME1 formation is

```math
Y_{\mathrm{other},1}
+ \Phi_{\mathrm{feed}}Y_{\mathrm{terminal},2}
+ (\Phi_P-\Phi_{\mathrm{feed}})
= 1 .
```

This is a steady-source approximation, not a time-resolved ME1→ME2 simulation.

## 4. Real one-way transient coupling

`integrate_continuous_product_coupling` integrates the autonomous linear system

```math
\frac{dN_1}{dt}=F_1-J_1N_1, \qquad
\frac{dN_2}{dt}=C N_1-J_2N_2 .
```

Per grain, the transient code forms the same reactive-event flux and mapped feed:

```math
q_{P,i}(t)=k_{P,i}N_{1,i}(t),
\qquad
Q_j(t)=\sum_iC_{ji}\,q_{P,i}(t),
\qquad
\left.\frac{dN_{2,j}}{dt}\right|_{\mathrm{feed}}=Q_j(t).
```

The last equation applies to grains retained in ME2. Feed mapped into an absorbed ME2 grain is added directly to that well's `stab(W)` exit instead. Normalized spectra $`q_{P,i}(t)/\sum_mq_{P,m}(t)`$ and $`Q_j(t)/\sum_mQ_m(t)`$ are constructed only for output when their denominators are nonzero; the unnormalized $`Q_j(t)`$ is what enters the RHS, preserving zero flux and absolute amplitude.

The coupled product remains a loss in $`J_1`$, but is omitted from ME1's ordinary terminal-yield list. It is reported as transfer to ME2 instead, preventing double counting. Feed and mapping-loss accumulators are integrated with the populations.

For each Rosenbrock stage, with $`G_1=sI-J_1`$ and $`G_2=sI-J_2`$, the block-triangular solve is

```math
x_1=G_1^{-1}b_1, \qquad
x_2=G_2^{-1}(b_2+C x_1).
```

The feed/loss rows use the same shift convention as the existing exit accumulators. The implementation reuses the two existing banded `MasterEquationSystem` factorizations. It does not interpolate output tables, reconstruct an energy-resolved source from scalar yields, or normalize the source inside the RHS.

At each requested output time, `CoupledTimePoint` provides well populations, terminal yields, instantaneous feed and mapping-loss rates, cumulative feed/loss, and optionally normalized product/feed spectra. Zero flux gives zero rates and `None` spectra. Negative or nonfinite accepted reactive-event spectra are errors whether spectra are enabled or disabled.

`feed_amount` is a diagnostic transfer ledger, not another physical compartment. The reported physical inventory is

```math
\sum N_1 + \sum Y_{1,\mathrm{other}}
+ \sum N_2 + \sum Y_2 + A_{\mathrm{mapping\ loss}},
```

and excludes `feed_amount`. Significant mapping loss is rejected; any accepted residual loss remains explicit in this inventory.

## 5. Current limits

- **Rust API only:** no deck parser or CLI keywords have been added.
- **One channel and one receiving well per coupling step**, with no ME2→ME1 feedback. Multiple future feeding channels must be combined as raw fluxes or yield-weighted mapped spectra, never as unweighted normalized spectra.
- **Matching grain widths:** explicit rebinning and energy-reference review are required otherwise.
- **Transient initial/boundary model:** fixed shared `Conditions`, continuous **unit** formation in ME1, zero initial populations, and one selected product channel. Extensive results scale linearly with the actual ME1 formation rate. Arbitrary initial ME2 populations, independent ME2 sources, and time-dependent bath histories are not part of this runner.
- **Optional spectral storage:** normalized transient spectra cost $`O(\text{output times}\times\text{grains})`$ memory and can be disabled with `record_spectra = false`. Output rates and validation are still performed.
- **Reservoirs:** grain spectra expanded from a reservoir use the operator's model-consistent Boltzmann weights; they are not independently resolved intra-reservoir dynamics.
- **PO14 scope:** the shift/convolution model is an approximation for exothermic coupling, not a final-product energy-partitioning or reaction-dynamics treatment.

## 6. Main API and implementation files

| item | location |
|---|---|
| `ReactiveEventSpectrum`, `ProductChannelId` | `src/masterequation/chemical_activation_observables.rs` |
| `run_chemical_activation_with_product_spectra` | `src/masterequation/chemical_activation_driver.rs` |
| `ProductCouplingStep`, `ProductEnergyMap`, `project_product_spectrum` | `src/masterequation/product_coupling.rs` |
| `run_product_coupled_activation`, `write_product_spectra_csv` | `src/masterequation/product_coupling.rs` |
| `integrate_continuous_product_coupling`, `CoupledTimeEvolution` | `src/masterequation/coupled_time_integration.rs` |

The original `run_chemical_activation`, `evaluate_observables`, `exit_definitions`, `TimeIntegrationSettings`, and Rosenbrock `StiffSystem` entry points remain available.

## 7. Verification

The tests are numerical and accounting tests, not a claim of new experimental predictive validation. They cover PO14 shift/convolution references, explicit and fractional energy offsets, rate-weighted rather than well-population spectra, bitwise compatibility of the original steady runner, manual fixed-source ME2 reproduction, CSV export, absolute coupled mass balance, truncation and grain-width rejection, subnormal mass/shape restoration, integer-boundary errors, a full dense-matrix coupled stage solve, analytical continuous-feed solutions, absorbed feed, duplicate well names, and spectra-enabled/disabled validation equivalence.

Focused release-mode results after the independent-review fixes:

| feature leg | steady coupling | transient coupling |
|---|---:|---:|
| default | 9 passed (`/tmp/marxus-final-product-default.log`) | 6 passed (`/tmp/marxus-final-time-default.log`) |
| `--no-default-features` | 9 passed (`/tmp/marxus-final-product-nodefault.log`) | 6 passed (`/tmp/marxus-final-time-nodefault.log`) |

Full constrained `--all-targets` release runs were then executed sequentially with at most four cores and 8 GiB:

| feature leg | library | legacy demos | total passed | ignored | log |
|---|---:|---:|---:|---:|---|
| default | 512 passed | 84 passed | **596** | 1 | `/tmp/marxus-scoped-full-default.log` |
| `--no-default-features` | 510 passed | 82 passed | **592** | 1 | `/tmp/marxus-scoped-full-nodefault.log` |

Both full runs had **0 failures**. The ignored test in each library leg is the explicitly enabled performance comparison, not a coupling test.

The post-fix legacy direct-integration suite also passed 7/7 (`/tmp/marxus-final-direct-default.log`). The steady mapping and transient block formulation were independently reviewed, and the identified coupling issues were fixed before these runs.

## 8. Reference

- M. Pfeifle and M. Olzmann, *Int. J. Chem. Kinet.* **46**, 231 (2014), especially eqs. 10–13 and pp. 236–237. Cited in the source as PO14.
