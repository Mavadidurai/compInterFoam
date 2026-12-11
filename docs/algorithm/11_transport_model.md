# 11. Transport model (laminar viscosity)

Source at commit `4fbae97`. Files: `src/compressibleInterPhaseTransportModel.C` (264 lines) and `src/compressibleInterPhaseTransportModel.H`. Input: `constant/turbulenceProperties` (`simulationType laminar` in the cases). Equations: [MODEL.md §7.2](../MODEL.md).

## What it computes

The viscous stress in the momentum equation ([07_momentum_pressure.md](07_momentum_pressure.md)) and the effective thermal diffusivity of the mixture. In the cases the flow is **laminar**: the stress is μ(∇U + ∇Uᵀ − ⅔(∇·U)I), with the mixture viscosity μ = α μ₁ + (1 − α) μ₂ from the two phases' thermophysical properties:
- titanium: 2.35e-3 Pa s;
- air: 1.8e-5 Pa s.

## Algorithm

1. **Constructor** (`:27–177`):
   - Read `simulationType` from a dictionary named after `compressible::turbulenceModel::typeName`, or else from `turbulenceProperties` (Part 2, §2.3). This read only decides whether `twoPhaseTransport` was asked for. The model itself is built by `turbulenceModel::New`, which reads `turbulenceProperties`.
   - A per-phase transport (`twoPhaseTransport`) needs a dictionary for each phase. In OpenFOAM v2406 it is switched off with a note, and the solver falls back to one mixture model: `compressible::turbulenceModel::New(rho, U, rhoPhi, mixture)`.
   - For `laminar` this is the plain Newtonian stress.
2. **`divDevRhoReff(U)`** (`:217–234`): the viscous term of the momentum matrix (`UEqn.H:5`), from the mixture model's `divDevRhoReff`.
3. **`alphaEff()` and `kappaEff()`** (`:179–215`): the effective thermal diffusivity and conductivity, the mixture value plus the turbulent part, which is 0 for laminar flow. Only `kappaEff()` is used, in the mixture-temperature equation (`TEqn.H:749`). `alphaEff()` is never called.
4. **`correctPhasePhi()`** (`:236–249`): updates the per-phase mass fluxes when `twoPhaseTransport` is active. It does nothing in the cases; it is called after the α solve.
5. **`correct()`** (`:251–263`): corrects the turbulence model when `pimple.turbCorr()` (`compInterFoam.C:1851–1854`; by default only in the final outer iteration [UNCERTAIN: `turbOnFinalIterOnly` default from memory]). A laminar model has nothing to correct.

## Notes

- The `kOmegaSST` and `Smagorinsky` blocks in `turbulenceProperties` sit inside a `/* … */` comment (lines 20–60 in all four cases), so they are not even part of the dictionary.
- **Test** ([VERIFICATION.md §2.3](../VERIFICATION.md)): the viscous term, a decaying pipe flow with an exact solution, matches the decay rate νk² within −0.12 %.

---

# Part 2: implementation in full

Source read at the current branch head: `src/compressibleInterPhaseTransportModel.C` (264 lines) and `.H` (106 lines); call sites `createFields.H:566–573`, `compInterFoam.C:1723, 1851–1854`, `UEqn.H:5`, `TEqn.H:749`; `twoPhaseMixtureThermo.C:2338–2356` (`kappaEff`).

## 2.1 Where it runs

| When | Call | Line |
|---|---|---|
| start-up | constructed with (ρ, U, φ, ρφ, αφ₁₀, mixture) | `createFields.H:566–573` |
| each outer iteration, after the α sub-cycles | `correctPhasePhi()`: returns at once | `compInterFoam.C:1723` |
| each thermal solve | `kappaEff()` in the Laplacian of the mixture-temperature equation | `TEqn.H:749` |
| each momentum predictor | `divDevRhoReff(U)` | `UEqn.H:5` |
| end of an outer iteration, if `pimple.turbCorr()` | `correct()` → `turbulence_->correct()` | `compInterFoam.C:1851–1854` |

## 2.2 All inputs

| Input | Where | Default | Cases |
|---|---|---|---|
| `simulationType` | `constant/turbulenceProperties` | `laminar` if no file or no key (`:43`) | `laminar` (all four) |
| laminar sub-model | `turbulenceProperties` → `laminar { model …; }` | Stokes when absent [Medium: OpenFOAM v2406 behaviour from memory] | absent, so Stokes |
| μ₁ (metal) | `thermophysicalProperties.metal`, `transport const` | — | 2.35e-3 Pa s |
| μ₂ (gas) | `thermophysicalProperties.air` | — | 1.8e-5 Pa s |
| Pr₁, Pr₂ and Cp₁, Cp₂ (for κ) | same files | — | 0.032 and 650 J/(kg K) (metal); 0.7 and 1000 J/(kg K) (gas) |
| per-phase dictionaries (only for `twoPhaseTransport`) | `momentumTransport.<phase>` or `phase{1,2}{RAS,LES,Laminar}Properties` | — | none |

## 2.3 Constructor step by step (`:27–177`)

1. Store references to the mixture, φ, ρφ and αφ₁₀. Set `twoPhaseTransport_` = false.
2. `readSimulationType(name)`: if `constant/<name>` exists as an `IOdictionary` and has `simulationType`, read it. It is tried first with `compressible::turbulenceModel::typeName`, then with `turbulenceProperties`. In the cases only `turbulenceProperties` exists [the exact `typeName` string in v2406 is not checked here: OpenFOAM is not installed in this container; it is not `turbulenceProperties`, otherwise the second call would be redundant].
3. If `simulationType == twoPhaseTransport`:
   - check the per-phase dictionaries (**fatal** if either is missing);
   - build α-ρ-φ fields for both phases: interpolate(ρ₁)·αφ₁₀ and interpolate(ρ₂)(φ − αφ₁₀);
   - print a note and **set `twoPhaseTransport_` back to false**.
4. Always: `turbulence_ = compressible::turbulenceModel::New(ρ, U, ρφ, mixture)`. This reads `turbulenceProperties` again and selects the model by its own `simulationType`. With `laminar` it selects the laminar model, Stokes by default.

## 2.4 Member functions

- **`divDevRhoReff(U)`** (`:217–234`). It returns `turbulence_->divDevRhoReff(U)`. For Stokes this is

  −∇·(μ dev2((∇U)ᵀ)) − ∇·(μ ∇U)

  with the second term implicit, and ρ ν_eff = μ, the mixture viscosity [Medium: form of the v2406 Stokes model from memory].
  - μ = α₁ μ₁ + α₂ μ₂ (`twoPhaseMixtureThermo` `correct()`), with μ₁ = 2.35e-3 and μ₂ = 1.8e-5 Pa s.
  - On faces μ is interpolated linearly (`Gauss linear corrected`), i.e. an arithmetic face mean across the interface.
  - The `twoPhaseTransport_` branch is unreachable after the constructor (it would be fatal).
- **`kappaEff()`** (`:198–215`). It returns `mixture_.kappaEff(alphat)` = α₁ κ_eff,1 + α₂ κ_eff,2, with α_t = 0 for laminar flow.

  With `transport const`, κ = C_p μ/Pr:
  - metal: κ₁ = 650 × 2.35e-3/0.032 = 47.7 W/(m K);
  - gas: κ₂ = 1000 × 1.8e-5/0.7 = 0.0257 W/(m K).

  This conductivity is used only by the mixture temperature T. In metal cells (α > 0.9) T is projected onto T_l ([02a](02a_TEqn.md)). The lattice uses the two-temperature model's own k_l ([02](02_two_temperature.md)).
- **`alphaEff()`** (`:179–196`): never called (grep over `src/`).
- **`correctPhasePhi()`** (`:236–249`): returns because `twoPhaseTransport_` is false.
- **`correct()`** (`:251–263`): `turbulence_->correct()`. For Stokes it does essentially nothing.

## 2.5 Findings

1. **Laminar Stokes with the arithmetic mixture viscosity in all four cases.** The commented-out RAS/LES blocks are not part of the dictionary. [High for the selection path in this file. Medium for the internal form of Stokes, from memory of v2406.]
2. **`twoPhaseTransport` cannot be used.** If the dictionaries are missing, it is fatal. If they are present, it is silently dropped to the mixture model after building two unused fields, and `turbulenceModel::New` would then be given `simulationType twoPhaseTransport`. That is not a compressible turbulence-model type, so it would most likely stop there [UNCERTAIN: not run].
3. **`alphaEff()` is dead code.**
4. **The turbulence model keeps a reference to ρφ**, which `UEqn.H` and `pEqn.H` overwrite with interpolate(ρ)φ ([07](07_momentum_pressure.md) Part 2, finding 3). The laminar stress does not use ρφ, so this has no effect here. A RAS model's convection terms would use the overwritten ρφ [Medium].
5. **The metal density differs between cases:**
   - 4506 kg/m³ in the mesh study;
   - 4515 kg/m³ in the axisymmetric case and both 1-D columns (`thermophysicalProperties.metal`).

   This is the same split as the pocket's `metalDensity` ([06](06_vapour_pocket.md) Part 2). It does not affect the transport model, but it does affect every mass and momentum comparison between the two 2-D cases (0.2 %).

## 2.6 Confidence check

| Claim | Confidence | Why |
|---|---|---|
| §2.1–2.4 match this file and its call sites | High | read line by line; call sites found by grep |
| Stokes is selected and its stress form | Medium | the file only forwards to OpenFOAM; v2406 internals from memory, not checked against installed headers |
| κ values | High for the arithmetic | from the case files and κ = C_p μ/Pr for `transport const` |
| Finding 2 (fatal in `New`) | Low–Medium | not run |
| Finding 5 densities | High | grep of all four `thermophysicalProperties.metal` |
