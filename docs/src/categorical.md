# Categorical Blueprint (`CategoricalEcosystemEnergetics.jl`)

`EcosystemEnergetics.jl` follows **ADR 0009**: the core package is strictly Catlab-free
(zero `Catlab`, `GATlab`, or `ACSets` dependencies, and zero use of reserved categorical
names such as `compose`, `otimes`, `id`, `mcopy`, `delete`, `braid`, `dom`, or `codom`),
while exposing exact conservation laws, weighted flow-network operators, and valuation
functors that lift cleanly into a thin companion package
**`CategoricalEcosystemEnergetics.jl`**.

This page documents the three categorical structures verified directly by algebraic law
tests in `test/test_algebraic_laws.jl`.

---

## 1. Open Stock-and-Flow Networks and Stoichiometric Cokernel Invariants

Every biogeochemical and mass-balance model in `EcosystemEnergetics.jl` — closed
[`NPZDModel`](@ref), steady-state [`EcopathBalance`](@ref), and dynamic
[`EcosimModel`](@ref) — is a concrete instance of an **open stock-and-flow network**
(Baez, Li, Libkind, Osgood & Patterson 2023, *Compositional Modeling with Stock and Flow
Diagrams*).

Formally, an open stock-and-flow diagram is a decorated cospan of finite sets of stocks
$S_{\mathrm{in}} \to V \leftarrow S_{\mathrm{out}}$ whose apex carries:

- a finite set of **stocks** (compartments) $V$ with state $u \in \mathbb{R}_{\ge 0}^{|V|}$,
- a finite set of **flows** $E$ with source/target incidence maps $s, t : E \to V \cup \{0\}$
  (where $0$ denotes the external environment: imports, exports, and respiratory dissipation),
- a **stoichiometry / incidence matrix** $S \in \mathbb{R}^{|V| \times |E_{\mathrm{int}}|}$
  encoding the net change in each stock per unit internal flow, and
- a non-negative **flow-rate map** $v(u, t) \in \mathbb{R}_{\ge 0}^{|E|}$.

The induced dynamics take the universal form:

```math
\frac{du}{dt} \;=\; S\, v_{\mathrm{int}}(u, t) \;+\; b_{\mathrm{in}}(t) \;-\; b_{\mathrm{out}}(u, t).
```

### Exact Conservation Laws as Stoichiometric Cokernel Invariants

A linear functional $c \in \mathbb{R}^{|V|}$ is a **conserved quantity** of the closed
stock-and-flow network if and only if $c$ lies in the **left null-space (cokernel)** of the
internal stoichiometry matrix $S$:

```math
c^\top S \;=\; \mathbf{0}^\top
\quad\Longrightarrow\quad
\frac{d}{dt}\bigl(c^\top u(t)\bigr) \;=\; c^\top S\, v_{\mathrm{int}}(u, t) \;\equiv\; 0.
```

Two exact instances are verified in `test/test_algebraic_laws.jl`:

1. **Closed NPZD nitrogen/mass conservation ([`npzd_stoichiometry_matrix`](@ref))**:
   With $c = \mathbf{1}_4 = (1, 1, 1, 1)^\top$, every column of the $4 \times 6$ NPZD
   stoichiometry matrix sums identically to zero ($\mathbf{1}_4^\top S = \mathbf{0}_6^\top$).
   Because every explicit Runge–Kutta method is a linear combination of stage derivatives,
   [`simulate_npzd`](@ref) preserves $N(t) + P(t) + Z(t) + D(t) = M_{\mathrm{total}}$ to
   machine precision (`< 1e-12`) without projection or clipping.
2. **Ecopath steady-state flow balance and Ecosim zero-drift equilibrium**:
   At steady state ($du/dt = 0$, $BA = 0$), [`balance_ecopath`](@ref) constructs internal
   predation/detritus flows $F$, external inputs $IN$, exports $EX$, and respirations $R$
   satisfying exact Kirchhoff flux balance at every stock:
   ```math
   \sum_{k} F_{ki} + IN_i \;=\; \sum_{k} F_{ik} + EX_i + R_i \qquad \forall i \in V,
   ```
   and [`EcosimModel`](@ref) calibrates foraging-arena attack rates and vulnerabilities so
   that $v_{\mathrm{int}}(B^*) + b_{\mathrm{in}} - b_{\mathrm{out}}(B^*) = \mathbf{0}$
   to `< 1e-13` for all $v_{ij} \ge 1$.

---

## 2. ENA Flow Graphs as Weighted Substochastic Categories

An ecological [`FlowNetwork`](@ref) with compartment throughflows $T_i > 0$ induces a
**substochastic transition matrix** $G \in [0, 1]^{n \times n}$ with entries
$G_{ij} = F_{ij} / T_i$ (fraction of compartment $i$'s outflow entering compartment $j$,
with boundary leakage $1 - \sum_j G_{ij} = (EX_i + R_i) / T_i \ge 0$).

In the monoidal category $\mathbf{SubStoch}$ of finite sets and substochastic matrices
(the Kleisli category of the subdistribution monad on $\mathbf{FinSet}$, directly
compatible with `MarkovCategories.jl` and `FiniteKernels.jl`):

- **Path composition** is matrix multiplication $G^k$ (the $k$-step transfer probabilities
  of a unit of energy entering compartment $i$).
- **Transitive closure (free reflexive-transitive enrichment over the nonnegative real
  semiring)** is the **Leontief inverse** computed by [`ena_metrics`](@ref):
  ```math
  N \;=\; \sum_{k=0}^{\infty} G^k \;=\; (I - G)^{-1},
  ```
  whose diagonal entries determine compartment cycling efficiencies $RE_i = 1 - 1 / N_{ii}$
  and the Finn Cycling Index $\mathrm{FCI} = (\sum_i T_i RE_i) / \sum_i T_i$.
- **Canonical trophic aggregation ([`lindeman_spine`](@ref))** is the discrete-time Markov
  pushforward of basal trophic indicators under the living diet matrix $P$:
  $A_{k, \cdot} = (P^{k-1} v_1)^\top$, yielding a column-stochastic morphism $A$ from
  compartments to discrete Lindeman trophic levels whose first moment recovers fractional
  trophic levels identically ($\sum_k k A_{k, i} = TL_i$).
- **Information-theoretic channel decomposition (Ulanowicz 1986)**: normalising the
  extended $(n+3) \times (n+3)$ boundary flow matrix by Total System Throughput
  $T_{\cdot\cdot}$ yields a joint probability law $p(i, j) = E_{ij} / T_{\cdot\cdot}$ whose
  mutual information scales to Ascendency $A = T_{\cdot\cdot}\, I(X; Y)$ and joint entropy
  scales to Development Capacity $C = T_{\cdot\cdot}\, H(X, Y)$, obeying the exact
  non-negative decomposition $C = A + \Phi$ ($\Phi = T_{\cdot\cdot}\, [H(X|Y) + H(Y|X)] \ge 0$).
- **Signed feedback closure ([`mixed_trophic_impact`](@ref))**: replacing the nonnegative
  substochastic kernel $G$ by the signed direct-impact kernel $Q = g - f^\top$ gives the
  signed Neumann closure $\mathrm{MTI} = (I - Q)^{-1} - I$, capturing direct interactions
  plus all higher-order indirect cascades.

---

## 3. Weitzman Declining Discounting as Convex Mixtures of Exponential Valuation Functors

Constant continuous discounting at rate $r$ defines a **strict monoidal homomorphism
(valuation functor)** from the additive time monoid $(\mathbb{R}_{\ge 0}, +, 0)$ to the
multiplicative discount monoid $((0, 1], \cdot, 1)$:

```math
D_r(t_1 + t_2) \;=\; e^{-r(t_1 + t_2)} \;=\; D_r(t_1) \cdot D_r(t_2), \qquad D_r(0) = 1.
```

Under persistent uncertainty over future discount rates $(r_k, p_k)$ with $\sum_k p_k = 1$,
Weitzman (1998) discounting ([`weitzman_discount`](@ref), [`WeitzmanSchedule`](@ref))
forms the **convex mixture** of exponential valuation functors:

```math
A(t) \;=\; \sum_{k=1}^{K} p_k\, D_{r_k}(t) \;=\; \sum_{k=1}^{K} p_k\, e^{-r_k t}.
```

Because a non-degenerate convex combination of distinct exponentials is strictly
log-convex, $A(t)$ is **super-multiplicative** rather than multiplicative — i.e., a **lax
monoidal valuation map**:

```math
A(t_1 + t_2) \;\ge\; A(t_1) \cdot A(t_2), \qquad
A(t) \;\ge\; D_{\mathbb{E}[r]}(t),
```

with instantaneous forward discount rate $r_{\mathrm{CE}}(t) = -A'(t)/A(t)$ satisfying the
exact Gibbs–Boltzmann variance-decay identity:

```math
\frac{d}{dt}\, r_{\mathrm{CE}}(t) \;=\; -\operatorname{Var}_{w(t)}(r) \;\le\; 0,
\qquad
\lim_{t \to \infty} r_{\mathrm{CE}}(t) \;=\; \min_{k:\, p_k > 0} r_k.
```

In [`natural_capital_npv`](@ref), the valuation functional is linear over
[`EcosystemServiceAccount`](@ref) streams (strong additivity across services and
categories: $\mathrm{NPV}(S_1 \oplus S_2) = \mathrm{NPV}(S_1) + \mathrm{NPV}(S_2)$),
lifting cleanly into multi-attribute payoff tables via
[`natural_capital_decision_problem`](@ref).

---

## 4. Mapping Core Primitives to `CategoricalEcosystemEnergetics.jl`

| `EcosystemEnergetics.jl` (Catlab-free core) | `CategoricalEcosystemEnergetics.jl` (Catlab layer) |
|---|---|
| [`NPZDModel`](@ref) & [`npzd_stoichiometry_matrix`](@ref) | Open Stock-and-Flow `DecoratedCospan` with cokernel conservation witness |
| [`EcopathBalance`](@ref) & [`FlowNetwork`](@ref) | Weighted substochastic morphism in $\mathbf{SubStoch}$ / `MarkovCategories` |
| [`ena_metrics`](@ref) (`leontief_matrix`) | Free $\mathbb{R}_{\ge 0}$-enriched transitive closure $(I - G)^{-1}$ |
| [`lindeman_spine`](@ref) | Trophic coarse-graining stochastic morphism $A : V \to \{1, \dots, m\}$ |
| [`WeitzmanSchedule`](@ref) & [`natural_capital_npv`](@ref) | Lax monoidal convex mixture of exponential valuation functors |
| [`ecosim_decision_problem`](@ref) / [`natural_capital_decision_problem`](@ref) | Decision-pipeline morphism into `CategoricalDecisionAnalysis` |
| `ResilienceCore.linearise` / `derivation_ledger` | Tangent-bundle linearisation & provenance audit functor |
