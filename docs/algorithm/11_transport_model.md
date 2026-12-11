# 11. Transport model (laminar viscosity)

Source at commit `4fbae97`. Files: `src/compressibleInterPhaseTransportModel.C` (264 lines) and `src/compressibleInterPhaseTransportModel.H`. Input: `constant/turbulenceProperties` (`simulationType laminar` in the cases). Equations: [MODEL.md §7.2](../MODEL.md).

## What it computes

The viscous stress in the momentum equation ([07_momentum_pressure.md](07_momentum_pressure.md)) and the effective thermal diffusivity of the mixture. In the cases the flow is **laminar**: the stress is μ(∇U + ∇Uᵀ − ⅔(∇·U)I), with the mixture viscosity μ = α μ₁ + (1 − α) μ₂ from the two phases' thermophysical properties:
- titanium: 2.35e-3 Pa s;
- air: 1.8e-5 Pa s.

## Algorithm

1. **Constructor** (`:40–178`):
   - Read `simulationType` from `momentumTransport`, or else `turbulenceProperties`.
   - A per-phase transport (`twoPhaseTransport`) needs a dictionary for each phase. In OpenFOAM v2406 it is switched off with a note, and the solver falls back to one mixture model: `compressible::turbulenceModel::New(rho, U, rhoPhi, mixture)`.
   - For `laminar` this is the plain Newtonian stress.
2. **`divDevRhoReff(U)`** (`:218–234`): the viscous term of the momentum matrix (`UEqn.H:5`), from the mixture model's `divDevRhoReff`.
3. **`alphaEff()` and `kappaEff()`** (`:180–216`): the effective thermal diffusivity and conductivity, the mixture value plus the turbulent part, which is 0 for laminar flow.
4. **`correctPhasePhi()`** (`:236–249`): updates the per-phase mass fluxes when `twoPhaseTransport` is active. It does nothing in the cases; it is called after the α solve.
5. **`correct()`** (`:251–263`): corrects the turbulence model when `pimple.turbCorr()`. A laminar model has nothing to correct.

## Notes

- The `kOmegaSST` and `Smagorinsky` blocks in `turbulenceProperties` are not read, because `simulationType` is `laminar`.
- **Test** ([VERIFICATION.md §2.3](../VERIFICATION.md)): the viscous term, a decaying pipe flow with an exact solution, matches the decay rate νk² within −0.12 %.
