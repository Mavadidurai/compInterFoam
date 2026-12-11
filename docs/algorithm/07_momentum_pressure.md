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
3. **Under-relaxation** by `URelaxationFactor` (code default 0.7; **0.3 in the cases**) on all but the final outer iteration (`:43–51`).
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
4. **Predicted flux:** HbyA = rAU · UEqn.H(), φ_HbyA = flux(HbyA) + φ_g. There is **no** `ddtCorr` term (stock `compressibleInterFoam` has one; Part 2 finding 2). MRF does nothing (`:14–248`). An optional mass-flux limit applies (`:221`).
5. **Volume sources** (`:250–330`):
   - **Per-phase compressibility** (stock form; **identically zero in all cases**, whose metal and gas both have constant density and ψ = 0, Part 2 finding 1): α_i ψ_i/ρ_i (∂p/∂t + U·∇p) and the material derivative of each phase's density. The older ddt(ρ)/ρ of the mixture acted as a false source wherever the interface moved and made |U| grow exponentially.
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

---

# Part 2: implementation in full

Source read at the current branch head: `src/UEqn.H` (438 lines), `src/pEqn.H` (916 lines), the helpers `recoilFaceValue` and `compInterFoamCoeffsDict` in `compInterFoam.C` (documented in [00a](00a_main_program_and_fields.md)).

## 2.1 Where they run

Per PIMPLE outer iteration (`compInterFoam.C:1709–1860`): α sub-cycles → T and two-temperature solves → `mixture.correct()` → `calculateRecoilPressure()` → **`UEqn.H`** → for each of `nCorrectors`: `calculateRecoilPressure()`, **`pEqn.H`**. Case PIMPLE settings: `momentumPredictor true`, `nOuterCorrectors 3`, `nCorrectors 3`, `nNonOrthogonalCorrectors 0`, `outerCorrectorResidualControl` on U and p_rgh (tolerance 1e-4, relTol 0.1), `p_rghRefCell 0`, `p_rghRefValue 101325`.

## 2.2 All inputs

`compInterFoamCoeffs` is read from `system/fvSolution` only (an empty dictionary if absent).

| Key | Read at | Default | Cases | Effect |
|---|---|---|---|---|
| `URelaxationFactor` | `UEqn.H:45` | 0.7 | 0.3 | `UEqn.relax` if 0 < f < 1 and not the final outer iteration |
| `maxKineticEnergyDensity` | `UEqn.H:53` | 1e12 J/m³ | not set | fatal if max ½ρ\|U\|² exceeds it (or is not finite) |
| `minUEqnDiag` | `UEqn.H:59` | 1e-9 | 1e-9 | adds Sp(floor) if min diagonal < floor; floors `UEqn.A()` for rAU. With ρ/Δt ≥ 1e3 never acts |
| `maxPressureGradient` | `UEqn.H:155`, `pEqn.H:372` | `GREAT` | 1e300 (off) | predictor ∇p clamp; corrector U/φ excess removal |
| `maxUEqnVelocity` | `UEqn.H:295` | `GREAT` | not set | velocity rescale after the predictor |
| `maxVaporVelocity` | `UEqn.H:378` | `GREAT` | not set | gas-cell (α < 0.1) speed rescale |
| `recoilFaceInterpolation` | `compInterFoam.C:120` | `localMax` | not set | `linear` or `localMax` face value of the recoil |
| `surfaceTensionInterfaceBand` | `pEqn.H:51` | true | true | CSF only in the band |
| `surfaceTensionBandLayers` | `pEqn.H:111` | 3 | not set | band width in cell layers |
| `momentumBudget` | `pEqn.H:177` | false | **true** | force budget on the final outer iteration; fields written on write steps |
| `maxMassFlux` | `pEqn.H:222` | `GREAT` | not set | clip of \|φ_HbyA\| per face |
| `pressureClamp`, `minPressure`, `maxPressure` | `pEqn.H:421–524`, `:635–790` | false, −`GREAT`, `GREAT` | false, −1e7, 5e9 | clamp only if on |
| `velocityAlphaThreshold` | `pEqn.H:822` | 0.01 | not set | diagnostics only |
| `maxReasonableVelocity`, `maxVelocity` | tracker | — | 1000, 0 | diagnostics only |
| `advancedInterfaceCapturing.maxRecoilPressure`, `recoilMax` | `pEqn.H:461–466`, `:678–683` | — | 5e9 | widen the clamp bounds (clamp is off) |
| `phaseChangeCoeffs.phaseChangeVolumeSource` | `pEqn.H:327–329` | true | **false** | (ρ₁/ρ₂ − 1) dgdt source |

Schemes and solvers used: `ddt(rho,U)` (Euler), `div(rhoPhi,U)` (`Gauss linearUpwind grad(U)`), the viscous term of the transport model, `grad(totalPressure)` (falls back to `default Gauss linear`), `snGrad` (`corrected`), `interpolate` (`linear`), the `p_rgh` solver.

## 2.3 `UEqn.H` step by step

1. Matrix: ddt(ρ, U) + div(ρφ, U) + MRF + `divDevRhoReff(U)` == fvOptions (`:1–8`). ρφ here is the α-consistent mass flux from the α solve ([03 Part 2](03_interface_transport.md)).
2. `fvOptions.constrain`. `totalPressure` = p_rgh (+ explosion/plasma pressures of the old model if on: off) (`:16–30`).
3. Relax with `URelaxationFactor` except on the final outer iteration (`:45–51`).
4. Diagonal floor (`:66–88`). Kinetic-energy check (`:90–115`).
5. **Predictor** (`:117–290`), if `momentumPredictor`:
   - g = ∇p_total (cell gradient, `fvc::grad`), minus `reconstruct`(p_r,f ∂α/∂n |S_f|) with p_r,f = `localMax` of `recoilPressure`;
   - non-finite components → 0 (warning); optional magnitude clamp;
   - verbose diagnostics every 10th step (pressure acceleration);
   - solve UEqn == −g; fvOptions; boundary update; K = ½|U|².
6. rAU = 1/max(A, floor) (`:292–315`).
7. Optional velocity limits (`:317–432`): off.
8. **φ = flux(U); ρφ = interpolate(ρ) φ; make relative** (`:436–438`).

## 2.4 `pEqn.H` step by step

1. rAU_f = interpolate(rAU); HbyA = `constrainHbyA`(rAU · UEqn.H(), U, p_rgh); φ_HbyA = flux(HbyA) (`:1–40`).
2. **Surface-tension band** (`:48–157`): CSF face force from `mixture.surfaceTensionForce()` = σκ_f ∂α/∂n. Band: cells on either side of a face crossing α = 0.5 (half-open, coupled patches included), widened by `surfaceTensionBandLayers` − 1 = 2 face-neighbour layers; the force is multiplied by `localMax`(band). Every 100th step on the first outer iteration, the band size is logged.
3. φ_g = (f_σ − g·h_f ∂ρ/∂n) rAU_f |S_f| (`:158–172`); the band-filtered f_σ is kept for the budget if on.
4. φ_g += p_r,f ∂α/∂n rAU_f |S_f| (`:192–196`); old-model explosion/plasma terms if on. φ_HbyA += φ_g (`:214`). MRF. Optional `maxMassFlux` clip.
5. `psiByRho` = α₁ψ₁/ρ₁ + α₂ψ₂/ρ₂ is built (`:260–265`) but **not used** afterwards.
6. Non-orthogonal loop (one pass here) (`:267–596`):
   - ρ₁_f, ρ₂_f; αφ₂ = φ − αφ₁ (`:297`);
   - dilatation_i = pos(α_i)[(ddt(α_i, ρ_i) + div(αφ_i ρ_i,f))/ρ_i − ddt(α_i) − div(αφ_i)] (`:298–315`);
   - Comp_i = (α_i ψ_i/ρ_i) `correction`(ddt(p_rgh)) + dilatation_i (`:331–343`);
   - pEqn: Comp₁ + Comp₂ + div(φ_HbyA) − laplacian(rAU_f, p_rgh) == f_PC (ρ₁/ρ₂ − 1) dgdt, f_PC = 0 in the cases (`:345–352`);
   - reference cell; solve (not relaxed);
   - final non-orthogonal pass: dgdtComp = α₁ (Comp₂ & p_rgh) − α₂ (Comp₁ & p_rgh) (`:365–369`); optional gradient excess; optional pressure clamp; **φ = φ_HbyA + pEqn.flux(); U = HbyA + rAU · reconstruct((φ_g + pEqn.flux())/rAU_f)** (`:527–529`);
   - force budget (final outer iteration): metal-weighted sums Σ α V f of the reconstructed surface-tension, gravity, pressure, recoil and total face forces, logged; force fields written on write steps (`:531–585`);
   - subtract the gradient excess from U and φ (0 here); boundary updates.
7. ρ = α₁ρ₁ + α₂ρ₂; ρφ = interpolate(ρ) φ; p = p_rgh + ρ g·h (`:598–603`).
8. Gas pressure check (compressible gas only: not the cases) (`:610–633`).
9. Second pressure clamp block (`:635–810`): bounds from the dictionary, widened to 1.5 × the larger of `maxRecoilPressure` and the current max recoil; applied only with `pressureClamp`; a **fatal error** if p is not finite and the clamp is off; a bound warning (at most 10) otherwise.
10. Diagnostics of the metal velocity against √(2 p_r,max/ρ₁) (`:816–915`). K = ½|U|² (`:916`).

## 2.5 Findings

1. **With the case inputs the solver is incompressible in both phases, so all the compressibility machinery is zero.** The gas is `rhoConst` and the metal `Boussinesq` with β = 0: both densities are constant and ψ = 0. Then Comp₁ = Comp₂ = 0 up to round-off (for constant ρ_i, ddt(α_i, ρ_i)/ρ_i = ddt(α_i) and div(αφ_i ρ_i,f)/ρ_i = div(αφ_i)), `dgdtComp` ≈ 0, and the pressure equation is div(φ_HbyA) = ∇·(rAU_f ∇p_rgh). Evaporated metal leaves α and is replaced by gas at 1.16 kg/m³ (no volume source), as the case comment says.
2. **No `ddtCorr` term in φ_HbyA** (`:29–40`). Stock `compressibleInterFoam` adds interpolate(ρ rAU) · `ddtCorr`(U, φ) [Medium confidence: from memory of the stock source]. Without it the face flux is not tied to the previous flux, which is a known cause of time-step-dependent results and of checkerboard modes at very small Δt in collocated solvers [UNCERTAIN for this solver: not tested]. Effect not measured.
3. **φ and ρφ are overwritten at the end of the predictor** (`UEqn.H:436–438`): φ = flux(U*) of the predicted velocity, ρφ = interpolate(ρ) φ. Stock does not do this. The only uses before the pressure solve replaces φ are αφ₂ = φ − αφ₁ in the dilatation (zero anyway with constant densities, finding 1) and the transport model's reference to ρφ ([11](11_transport_model.md)). With a compressible gas αφ₂ would no longer match the α transport [UNCERTAIN: consequence not tested]. `pEqn.H:600` overwrites ρφ the same way after each corrector; the next outer iteration's α solve restores the α-consistent ρφ before `UEqn.H` uses it.
4. **The predictor uses the cell gradient ∇p_rgh** and omits surface tension and gravity, while the corrector uses face forces. This affects only the predicted velocity (as the code comment says); with 3 outer iterations and residual control the converged step is set by the corrector [Medium: holds when the outer iterations converge].
5. **`psiByRho` is dead code** (`:260–265`). Harmless.
6. **`momentumBudget true` in the cases** costs several extra reconstructions per step and writes three extra fields at each write time. Diagnostics only.

## 2.6 Confidence check

| Claim | Confidence | Why |
|---|---|---|
| §2.2–2.4 match the code | High | read line by line |
| Finding 1 (compressible terms zero) | High | `thermophysicalProperties.*` read: `rhoConst` and `Boussinesq` β = 0; algebra of `:298–315` |
| Finding 2: stock has `ddtCorr` | Medium | from memory of OpenFOAM v2406 `compressibleInterFoam/pEqn.H` |
| Finding 2: effect | Low | not run |
| Finding 3 harmless in the cases | High | follows from finding 1 and the order of solves |
