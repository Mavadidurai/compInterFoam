# 7. Momentum, pressure and surface tension

Source at commit `4fbae97`. Files: `src/UEqn.H` (438 lines, momentum predictor) and `src/pEqn.H` (916 lines, pressure correctors). The surface tension comes from OpenFOAM's `interfaceProperties`, updated in `mixture.correct()`. Inputs: `PIMPLE` and `compInterFoamCoeffs` in `system/fvSolution`. Equations: [MODEL.md §7.2–7.3](../MODEL.md).

## What it computes

The velocity U and the pressure p (p_rgh = p − ρ g·h) of the two-phase mixture, with density ρ = αρ₁ + (1 − α)ρ₂:

∂(ρU)/∂t + ∇·(ρφU) − ∇·(μ_eff ∇U) = −∇p_rgh − (g·h)∇ρ + σκ∇α + p_r∇α

The last two terms are interface forces:
- **σκ∇α:** the continuum-surface-force (CSF) surface tension, with κ the curvature from the α gradient;
- **p_r∇α:** the recoil and trapped-vapour traction from [05_recoil.md](05_recoil.md) and [06_vapour_pocket.md](06_vapour_pocket.md).

Mass conservation comes from the pressure equation of `compressibleInterFoam`. The metal is incompressible: Boussinesq with β = 0, i.e. constant density. The gas is incompressible too (`rhoConst`).

## Algorithm

**Momentum predictor** (`UEqn.H`), once per PIMPLE outer iteration ([00_solver_loop.md](00_solver_loop.md), step 6.8):
1. **Momentum matrix:** ddt(ρ, U) + div(ρφ, U) + the viscous term of the transport model ([11_transport_model.md](11_transport_model.md)), plus `fvOptions` and the MRF term, which does nothing here.
2. **Pressure for the predictor:** `totalPressure` = p_rgh, plus the old model's explosion and plasma pressures when they are on, which they are not in the cases (`:18–30`).
3. **Under-relaxation** by `URelaxationFactor` (default 0.7) on all but the final outer iteration (`:43–60`).
4. **Kinetic-energy check** (`:92–115`): a fatal error if max ½ρ|U|² exceeds a ceiling. This catches a run-away before the solve.
5. **With `momentumPredictor`** (`:117–290`):
   - ∇p_total;
   - minus the recoil traction in face form: `fvc::reconstruct(p_r,f · snGrad(α) · |S_f|)`, with the face value from the larger neighbour (`recoilFaceValue`, `localMax`). It is the same face force as in `pEqn.H`, so predictor and corrector see the same force (`:142–152`);
   - any non-finite component is set to 0, and an optional `maxPressureGradient` clamp applies (1e300 in the case, i.e. off);
   - solve UEqn == −∇p_total + recoil.

   Surface tension and gravity enter only through the face force φ_g in the pressure equation. Stock `compressibleInterFoam` also puts them on the predictor's right-hand side; leaving them out changes only the predicted velocity, not the converged solution (`:120–126`).
6. **Optional gas-speed limit** `maxVaporVelocity` (off by default, because it does not conserve momentum, `:373–420`).

**Pressure correctors** (`pEqn.H`), `nCorrectors` times per outer iteration (3 in the case):
1. **Recoil traction refreshed:** `calculateRecoilPressure()` is called before each corrector in `compInterFoam.C`.
2. **Surface-tension face force** (`:42–170`). σκ_f snGrad(α) |S_f| from `mixture.surfaceTensionForce()`.
   - With `surfaceTensionInterfaceBand` (on), it is kept only on faces touching cells within `surfaceTensionBandLayers` (3) of an α = 0.5 crossing.
   - One layer had missed about 17 % of the force on a static drop; the band also stops spurious forces on bulk α dips.
3. **Face force φ_g** = [σκ snGrad α − (g·h)_f snGrad ρ + p_r,f snGrad α] |S_f| (`:186–212`). The recoil is the same face force as in the predictor.
4. **Predicted flux:** HbyA = rAU · UEqn.H(), φ_HbyA = flux(ρ, HbyA) + rAU_f φ_g, with the ddt correction; MRF does nothing (`:213–248`). An optional mass-flux limit applies (`:221`).
5. **Volume sources** (`:250–330`):
   - **Per-phase compressibility** (stock form): α_i ψ_i/ρ_i (∂p/∂t + U·∇p) and the material derivative of each phase's density. The older ddt(ρ)/ρ of the mixture acted as a false source wherever the interface moved and made |U| grow exponentially.
   - **Phase-change volume source** (ρ₁/ρ₂ − 1) dgdt, only with `phaseChangeVolumeSource true` (the code default). It is **false** in the cases, because turning metal into vapour at the constant gas density inflates its volume 3,890 times and double-counts with the recoil.
6. **Solve the p_rgh equation** in the stock arrangement (div φ_HbyA − laplacian(rAU_f, p_rgh) + compressibility = sources), with `pRefCell`/`pRefValue` when needed. The pressure matrix is not under-relaxed (`:269–360`).
7. **After the final non-orthogonal corrector:**
   - φ = φ_HbyA + pEqn.flux();
   - the compressibility dilatation `dgdtComp` is passed to the α equation (`:362–368`);
   - U = HbyA + rAU · reconstruct((φ_g + pEqn.flux())/rAU_f);
   - an optional pressure-gradient clamp affects U and φ only, never p_rgh (`:371–420`).
8. p = p_rgh + ρ g·h (`:602`).
   - **Gas pressure check:** with a compressible gas only, it is a fatal error if p ≤ 0 in a gas-containing cell. With the incompressible gas of the cases, tension is only reported (`:603–630`).
   - **Pressure clamp:** `minPressure`/`maxPressure` are applied only with `pressureClamp true` (`:635` onwards). It is off: it overwrote p after the solve, broke continuity, and crashed a development run (VERIFICATION §4).

## Notes

- **Defects fixed in this path** (VERIFICATION §4):
  - the recoil applied at half strength;
  - surface tension acting in a band one cell wide;
  - the sign of the pressure-equation flux (it had driven flow up the pressure gradient);
  - the false −ρU² pressure of a moving film. That one came from updating ρ inside the α sub-cycles ([03_interface_transport.md](03_interface_transport.md)).
- **Tests** ([VERIFICATION.md §2.3](../VERIFICATION.md)):
  - static drop: pressure jump within −2.75 % to −4.1 % of Laplace, not improving with refinement, a known limit of CSF;
  - spurious velocities 1.4–2.9 m/s;
  - viscous decay of a pipe flow, −0.12 %;
  - Galilean test: a film moving at −170 m/s keeps its velocity and its pressure within 0.1 %;
  - continuity residual of about 1e-3 1/s in the film;
  - serial and parallel runs identical to 8 digits in the original test.

  A later 1-D column split across 3 processes differed from serial by up to 8 K in the film temperature at 0.5 ps [cause not established].
- **Known limit:** the damping of a drop oscillation is several times too weak and does not improve with refinement (VERIFICATION §5, item 1). The cause is in the interface numerics, not the viscous term.
