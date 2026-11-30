# EcosystemEnergetics.jl

Mass-balance food-web modelling, Ecological Network Analysis, dynamic foraging-arena
ecosystem simulation, ecological stoichiometry, Standard DEB bioenergetics, GUTS-RED
toxicokinetic–toxicodynamic survival modelling, and natural-capital accounting with
declining social discounting in Julia 1.13.

## Place in the ecosystem

`EcosystemEnergetics.jl` is the Catlab-free core energetics, stoichiometry, and
natural-capital layer of the `ecorecipes` ecosystem (ADR 0009):

- **Hard `[deps]`**: `EcologicalInterfaces` (via `[sources]` GitHub URL), `ForwardDiff`,
  `JuMP` (solver-agnostic; never a solver in `[deps]`), `Tables`, and Julia standard
  libraries (`LinearAlgebra`, `Logging`, `Random`, `Statistics`).
- **Solver-agnostic and ODE-solver-free core**: `HiGHS` lives only in `[extras]` and
  `vignettes/Project.toml`; built-in fixed-step RK4 integrates all ODEs in core without
  requiring `OrdinaryDiffEq` in `[deps]`.
- **Weak-dependency extensions (`ext/`)**:
  - `ResilienceCore` → `EcosystemEnergeticsResilienceCoreExt` (`ResilienceCore.linearise`
    via `ForwardDiff.jacobian` on `EcosimModel`, `NPZDModel`, `LoladzeModel`, plus
    `derivation_events` / `derivation_ledger`).
  - `DecisionAnalysis` → `EcosystemEnergeticsDecisionAnalysisExt`
    (`ecosim_decision_problem`, `natural_capital_decision_problem`).
  - `AdaptiveManagement` → `EcosystemEnergeticsAdaptiveManagementExt`
    (`ecosim_operating_model` for closed-loop ecosystem MSE).
  - `SciMLBase` → `EcosystemEnergeticsSciMLBaseExt` (`to_ode_problem` on all five ODE
    models).
- **Zero precompilation method overwrites**: public extension stubs dispatch via
  `Base.get_extension(EcosystemEnergetics, ...)` and throw
  `MissingEnergeticsExtensionError` when the weakdep is unloaded.

## Invariants that must not be broken

- **Strictly Catlab-free (ADR 0009)**: zero `Catlab`, `GATlab`, or `ACSets` in `[deps]`,
  `[weakdeps]`, `[extras]`, `docs/`, or `vignettes/`. Never define or export `:compose`,
  `:otimes`, `:id`, `:mcopy`, `:delete`, `:braid`, `:dom`, `:codom`, `:regret`, or
  `:regrets` (enforced by `test/test_docstrings.jl` and `test/test_algebraic_laws.jl`).
- **Keep every `[sources]` entry a GitHub URL** (except `{path = ".."}` in `docs/` and
  `vignettes/` for the package itself).
- **Immutability**: every model, balance, network, account, and simulation result struct is
  immutable and defensively copies caller arrays on construction.
- **Indexing conventions**:
  - Ecopath diet matrix `diet[j, i] = DC_{ji}`: fraction of predator `j`'s consumption
    drawn from prey `i`.
  - ENA flow matrix `flows[i, j]`: directed biomass/energy flow FROM compartment `i` TO
    compartment `j`.
  - Mixed Trophic Impact `total_impact[i, j]`: direct + indirect effect of impacting group
    `i` on impacted group `j`, `MTI = (I - Q)⁻¹ - I` with `q_{ij} = g_{ij} - f_{ji}`.
- **Exact conservation laws**:
  - `balance_ecopath` produces a strictly steady-state balanced `FlowNetwork` (`|in - out|
    < 1e-12`) and satisfies `M2_i + F_i + M0_i + (E_i + BA_i)/B_i == (P/B)_i`.
  - `EcosimModel` satisfies exact zero baseline drift (`‖ecosim_rhs(m, B*, 0.0)‖∞ < 1e-13`)
    when `biomass_accumulation == 0`, for every vulnerability `v >= 1`.
  - Closed `NPZDModel` (`external_input == 0`, `sinking_loss == 0`) obeys stoichiometric
    cokernel conservation `1ᵀ S == 0` and RK4 mass drift `< 1e-12`.
  - `StandardDEB` obeys exact kappa-rule flux conservation `p_C == (p_S + p_G) + (p_J + p_R)`
    and von Bertalanffy asymptotic length `L_inf = f * L_m`.
  - `weitzman_discount` obeys monotone declining `r_CE(t)` with exact derivative
    `-Var_{w(t)}(r)` and asymptotic limit `min_{p_k > 0} r_k`.
- **No `Core.Box` closures**: enforced by `test/test_docstrings.jl`.
- **Typed exceptions (ADR 0013)**: concrete subtypes of `EnergeticsError` (`MassBalanceError`,
  `StoichiometryError`, `ThermodynamicError`, `MissingEnergeticsExtensionError`); invalid
  arguments raise `ArgumentError`; never call bare `error(...)`.

## Cross-language validation

- `validation/energetics_reference.R` (R `NetIndices` 1.4.4.1 & `deSolve` 1.42) and
  `validation/scipy_energetics_reference.py` (Python `numpy` 2.0.2 & `scipy` 1.13.1) write
  provenance-stamped JSON fixtures to `test/fixtures/validation/`.
- `test/test_validation.jl` reads only those JSON fixtures, keeping `Pkg.test()` 100% pure
  Julia with zero R or Python runtime dependency. Never copy GPL R source code into the
  package (see `validation/README.md`).

## Commands

```sh
julia +1.13 --project -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
julia +1.13 scripts/render_vignettes.jl
julia +1.13 scripts/sync_vignettes.jl [--check]
julia +1.13 --project=docs docs/make.jl --no-deploy
```

## Style

`JuliaFormatter` v2 (`style = "yas"`); `snake_case` functions, `CamelCase` types, leading
underscore for internals; British spelling in prose and American in identifiers; no emojis.
Every exported name owned by `EcosystemEnergetics` has a docstring (`test/test_docstrings.jl`)
and appears in `docs/src/api/*.md` (strict Documenter build).
