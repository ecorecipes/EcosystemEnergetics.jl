# Cross-language validation against R (`NetIndices`, `deSolve`) and Python (`numpy`, `scipy`)

Independent numerical cross-validation of `EcosystemEnergetics.jl` against:

1. **R `NetIndices` 1.4.4.1** (`GenInd`, `UncInd`, `AscInd`, `PathInd`, `TrophInd`) on the
   classic Tilly (1968) / Ulanowicz (1986) **Cone Spring** 5-compartment flow network and a
   6-group, 2-fleet coastal marine food web.
2. **R `deSolve` 1.42** (`ode`, LSODA `rtol = 1e-11, atol = 1e-13` and RK4 for pulsed
   exposure) on five independent dynamical systems: closed mass-conserving NPZD, Loladze,
   Kuang & Elser (2000) across four light-enrichment regimes ($K \in \{0.40, 0.60, 1.25,
   2.00\}$), Kooijman (2010) Standard DEB ($f = 1.0, 0.6$), Jager et al. (2011) GUTS-RED-SD
   and GUTS-RED-IT (constant and two-pulse exposures), and Ecosim foraging-arena trajectories
   ($v = 1.2$ and $v = 10.0$).
3. **Python `numpy` 2.0.2 / `scipy` 1.13.1** (independent equation-level implementations) for
   the Ecopath linear mass-balance solve, `scipy.optimize.linprog` (`highs`) L1 mass
   rebalancing, Ulanowicz & Puccia (1990) Mixed Trophic Impact $(I - Q)^{-1} - I$, Ecosim
   zero-drift equilibrium and central finite-difference Jacobian, Weitzman (1998)
   certainty-equivalent declining discount rates and natural-capital NPV, and
   `scipy.optimize.brentq` GUTS-RED $LC_{50}(t)$ curves.

The scripts in this directory write provenance-stamped JSON fixtures into
`test/fixtures/validation/`; `test/test_validation.jl` reads only those JSON fixtures so
`Pkg.test()` remains 100% pure Julia with zero R or Python runtime dependency.

**Licence boundary:** R `NetIndices` and `deSolve` are licensed under the GPL, whereas
`EcosystemEnergetics.jl` is licensed under the MIT licence. Zero R source code is copied or
translated into this repository; only public API numerical outputs are compared through the
fixture JSON files.

## What is compared

| Quantity | Reference | Script | Fixture |
|:--|:--|:--|:--|
| Cone Spring & coastal marine ENA (`TST`, `T..`, `TSTC`, `FCI`, `FCIb`, `APL`, `AMI`, Ascendency, Capacity, Overhead, `A/C`, `TL`, `OI`, connectance, link density) | R `NetIndices` 1.4.4.1 | `validation/energetics_reference.R` | `test/fixtures/validation/r_energetics_reference.json` |
| Closed NPZD, Loladze (2000) ($K=0.40, 0.60, 1.25, 2.00$), Standard DEB ($f=1.0, 0.6$), GUTS-RED-SD & IT (constant & pulsed), Ecosim ($v=1.2, 10.0$) | R `deSolve` 1.42 | `validation/energetics_reference.R` | `test/fixtures/validation/r_energetics_reference.json` |
| Ecopath linear solve & L1 rebalancing LP, Mixed Trophic Impact, Ecosim equilibrium & Jacobian, Weitzman declining discount rates & NPV, GUTS $LC_{50}(t)$ | Python `numpy` 2.0.2 / `scipy` 1.13.1 | `validation/scipy_energetics_reference.py` | `test/fixtures/validation/python_energetics_reference.json` |

## Versions used

- **R**: `R version 4.6.0 (2026-04-24)`, `NetIndices` 1.4.4.1, `deSolve` 1.42, `jsonlite` 2.0.0.
- **Python**: Python 3.9.6, `numpy` 2.0.2, `scipy` 1.13.1 (`validation/requirements.txt`).
- **Julia**: Julia 1.13.4, `EcosystemEnergetics.jl` 0.1.0, `JuMP` 1.32.1, `HiGHS` 1.27.0,
  `ForwardDiff` 1.5.0.

## How to reproduce

From the package root:

```sh
Rscript validation/energetics_reference.R
python3 validation/scipy_energetics_reference.py
julia +1.13 --project -e 'using Pkg; Pkg.test()'
```

## Results

### 1. R `NetIndices` 1.4.4.1 versus `EcosystemEnergetics.jl`

| Benchmark | `EcosystemEnergetics.jl` | R `NetIndices` 1.4.4.1 | Max abs. diff | Notes |
|:--|--:|--:|--:|:--|
| Cone Spring `TST` (throughflow) | 30626.0 | 30626.0 | 0.0 | Tilly (1968) / Ulanowicz (1986) |
| Cone Spring `T..` (throughput) | 42445.0 | 42445.0 | 0.0 | Includes boundary flows |
| Cone Spring `TSTC` (cycled) | 2815.723487 | 2815.723487 | 8.6e-12 | `PathInd$TSTC` |
| Cone Spring `FCI` (Finn Cycling Index) | 0.09193899 | 0.09193899 | 2.4e-16 | `PathInd$FCI` |
| Cone Spring `APL` (avg. path length) | 2.59125137 | 2.59125137 | 4.4e-15 | `PathInd$APL` |
| Cone Spring `AMI` (bits) | 1.33644683 | 1.33644683 | 2.0e-15 | `UncInd$AMI` (`base = 2.0`) |
| Cone Spring Ascendency `A` | 56725.485526 | 56725.485526 | 7.3e-12 | `AscInd["Total", "Ascendency"]` |
| Cone Spring Capacity `C` | 135864.731912 | 135864.731912 | 2.9e-11 | `AscInd["Total", "Capacity"]` |
| Cone Spring Overhead `Phi` | 79139.246385 | 79139.246385 | 2.9e-11 | `AscInd["Total", "Overhead"]` |
| Cone Spring Relative Ascendency `A/C` | 0.41751443 | 0.41751443 | 1.7e-16 | `AscInd["Total", "ACratio"]` |
| Cone Spring Trophic Levels `TL` (5 groups) | `[1, 1, 2, 2.0315, 3.0315]` | `[1, 1, 2, 2.0315, 3.0315]` | 5.8e-15 | `TrophInd$TL` |
| Cone Spring Omnivory Index `OI` (5 groups) | `[0, 0, 0, 0.03047, 0]` | `[0, 0, 0, 0.03047, 0]` | 3.5e-17 | `TrophInd$OI` |
| Coastal marine `TST` / `T..` | 2465.765 / 3545.765 | 2465.765 / 3545.765 | 0.0 | From `FlowNetwork(balance)` |
| Coastal marine `FCI` / `AMI` / `A/C` | 0.01444 / 1.6822 / 0.6288 | 0.01444 / 1.6822 / 0.6288 | 6.7e-16 | All 22 metrics match |
| Coastal marine `TL` (6 groups) | `[1, 2, 2.77, 3.247, 4.018, 1]` | `[1, 2, 2.77, 3.247, 4.018, 1]` | 2.0e-15 | Zero self-loops |

### 2. R `deSolve` 1.42 versus `EcosystemEnergetics.jl` (built-in RK4)

| Benchmark | Integrator step `dt` | Max abs. diff vs R `deSolve` | Notes |
|:--|--:|--:|:--|
| Closed NPZD ($t \in [0, 100]$, 4 states) | `0.02` | `3.3e-9` | Mass drift `6.7e-15` |
| Loladze (2000) $K = 0.40$ (C-limited eq.) | `0.02` | `1.1e-11` | `t ∈ [0, 300]` |
| Loladze (2000) $K = 0.60$ (Hopf limit cycle) | `0.02` | `2.1e-10` | `t ∈ [0, 300]` |
| Loladze (2000) $K = 1.25$ (P-limited eq.) | `0.02` | `1.3e-7` | `t ∈ [0, 300]` |
| Loladze (2000) $K = 2.00$ (grazer extinction) | `0.02` | `6.4e-8` | `t ∈ [0, 300]` |
| Standard DEB $f = 1.0$ ($L$, $E$, $E_R$) | `0.05` | `7.7e-13` ($L$), `6.4e-10` ($E$), `2.2e-3` ($E_R$) | Puberty switch at $E_H = E_H^p$ |
| Standard DEB $f = 0.6$ ($L$, $E$, $E_R$) | `0.05` | `1.5e-12` ($L$), `2.8e-10` ($E$), `0.0` ($E_R$) | Pre-puberty over `[0, 250]` |
| GUTS-RED-SD constant ($C = 3.0$, $S(t)$) | `0.005` | `1.3e-7` | Matches closed form too |
| GUTS-RED-SD two-pulse exposure ($S(t)$) | `0.01` | `8.0e-16` | Exact RK4 parity |
| GUTS-RED-IT two-pulse exposure ($S(t)$) | `0.01` | `6.7e-16` | Exact running-max parity |
| Ecosim coastal marine ($v = 1.2$, $E = [2, 1.5]$) | `0.01` | `1.8e-10` | All 6 biomasses, `t ∈ [0, 30]` |
| Ecosim coastal marine ($v = 10.0$, $E = [2, 1.5]$) | `0.01` | `6.2e-9` | All 6 biomasses, `t ∈ [0, 30]` |

### 3. Python `numpy` 2.0.2 / `scipy` 1.13.1 versus `EcosystemEnergetics.jl`

| Benchmark | `EcosystemEnergetics.jl` | Python `numpy`/`scipy` | Max abs. diff |
|:--|--:|--:|--:|
| Ecopath 6-group `EE` vector | `[0.375, 0.394, 0.791, 0.546, 0.381, 0.081]` | identical | `1.1e-16` |
| Ecopath L1 rebalancing LP objective (`ee_max = 0.95`) | `0.198538011696` | `0.198538011696` | `2.5e-16` |
| Mixed Trophic Impact — Cone Spring (`5 × 5`) | `MTI = (I - Q)⁻¹ - I` | identical | `2.2e-16` |
| Mixed Trophic Impact — Coastal marine (`6 × 6`) | `MTI = (I - Q)⁻¹ - I` | identical | `6.7e-16` |
| Ecosim baseline drift `‖dB/dt(B*)‖∞` | `8.9e-16` | `8.9e-16` | `< 1e-15` |
| Ecosim Jacobian (`ForwardDiff` vs central FD `h=1e-6`) | `6 × 6` exact AD | `6 × 6` FD | `1.1e-7` |
| Weitzman declining `r_CE(t)` ($t \in [0, 1000]$) | `[0.0325, ..., 0.0100]` | identical | `0.0` |
| Natural capital NPV (Weitzman vs constant 3.25%) | `961.5251` vs `733.5824` | `961.5251` vs `733.5824` | `1.1e-13` |
| GUTS-RED-SD `LC50(t)` ($t \in [1, 30]$) | exact root | `scipy.optimize.brentq` | `9.3e-13` |
| GUTS-RED-IT `LC50(t)` ($t \in [1, 30]$) | exact closed form | identical | `0.0` |

## Convention differences and findings

1. **R `NetIndices::TrophInd` handling of cannibalism (self-loops `F[i, i] > 0`)**:
   Cross-validation revealed that `NetIndices 1.4.4.1::TrophInd` zeroes the diagonal of the
   diet matrix without renormalising the predator's diet row. For a consumer deriving 80% of
   its diet from a primary producer ($TL = 1$) and 20% from cannibalism, `NetIndices::TrophInd`
   returns $TL = 1 + 0.8 \times 1 = 1.8 < 2$ (below a primary consumer), whereas the exact
   Levine (1980) / Christensen & Pauly (1992) linear system $(I - P) TL = \mathbf{1}$ solved
   by `EcosystemEnergetics.trophic_levels` yields $TL = 1.8 / (1 - 0.2) = 2.25$. On all
   food webs without cannibalism (`diag(F) == 0`, including Cone Spring and the coastal
   marine web), both implementations match to `5.8e-15`.
2. **Extended Ulanowicz boundary nodes (`Export` vs `Dissipation`)**:
   Keeping usable exports (`EX`, node $n + 1$) and respiratory dissipation (`R`, node $n + 2$)
   as distinct boundary sinks in the $(n + 3) \times (n + 3)$ extended flow matrix is
   essential to match Ulanowicz (1986) and `NetIndices::AscInd` (`Ascendency = 56725.486`,
   `Capacity = 135864.732` on Cone Spring; lumping `EX + R` into one sink would yield
   `56077.708` and `130265.428`).
3. **Loladze, Kuang & Elser (2000) multistability (`loladze_equilibria`)**:
   At high light ($K = 1.25$ and $K = 2.00$), the carbon-limited interior equilibrium
   $(x_c, y_c)$ continues to exist as an *unstable* equilibrium simultaneously with the
   stable phosphorus-limited equilibrium ($K = 1.25$) or the stable grazer-extinct boundary
   equilibrium ($K = 2.00$). `loladze_equilibria` enumerates every branch with its Jacobian
   spectral abscissa so `loladze_equilibrium` selects the locally stable attracting state
   (and the interior Hopf equilibrium when all equilibria are unstable).
4. **Standard DEB puberty threshold switching**:
   Because `dE_H/dt` switches from `p_R` to `0` and `dE_R/dt` switches from `0` to `p_R` at
   the discrete maturity threshold $E_H = E_H^p$, fixed-step RK4 (`dt = 0.05`) agrees with
   adaptive LSODA to `7.7e-13` in length $L$ and `6.4e-10` in reserve $E$, and to `2.2e-3 J`
   (`0.02%` relative) in cumulative reproduction buffer $E_R$ after the threshold crossing.
