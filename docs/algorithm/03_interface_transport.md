# 3. Interface transport (volume of fluid, MULES, compression)

Source at commit `4fbae97`. Files:
- `src/compressibleAlphaEqnSubCycle.H` (sub-cycling, mixture density);
- `src/alphaEqn.H` (578 lines, the α equation);
- `src/alphaSuSp.H` (phase-change source terms).

Inputs: `alphaControls` in `system/fvSolution`. Equations: [MODEL.md §7.1](../MODEL.md).

## What it computes

The metal volume fraction α (α₂ = 1 − α for the gas). It is transported with the flow plus an interface-compression flux, minus the metal lost to phase change:

∂α/∂t + ∇·(φ α) + ∇·(φ_r α(1 − α)) = (S_p + ∇·φ) α + S_u

(The (∇·φ) α term is the compressible dilatation; `divU` in the code, always present, see Part 2 §3.6.)

- **φ_r = c_α |φ/S_f| n̂_f:** the compression flux.
- **S_p, S_u:** the linearised phase-change sources.

It is solved with OpenFOAM's MULES limiter (explicit on steps Δt ≤ 1 ps, semi-implicit with an upwind predictor above that; Part 2 §3.2), which keeps 0 ≤ α ≤ 1 without diffusing the interface. It also gives the metal volume flux αφ (`alphaPhi10`), which the two-temperature model uses to move the temperatures with the metal.

## Algorithm

**Sub-cycling** (`compressibleAlphaEqnSubCycle.H`), once per PIMPLE outer iteration:
1. Split the step into `nAlphaSubCycles` sub-steps (from `fvSolution`). It is not tied to the electron sub-cycles (`:3–8`).
2. For each sub-step (`:56–80`):
   - with advanced capturing, refresh the interface data (`pInterfaceCapturing->correct()`);
   - clip α to [0, 1] and set α₂ = 1 − α;
   - solve `alphaEqn.H`;
   - accumulate the sub-step fluxes αφ and ρφ, weighted by Δt_sub/Δt.
3. After the sub-cycles, set the mixture density ρ = α ρ₁ + (1 − α) ρ₂ **once**. Updating it inside the sub-cycles stored an intermediate ρ as the old time, and gave a moving film a false pressure −ρU² (`alphaEqn.H:557–563`, fix in [VERIFICATION.md §4](../VERIFICATION.md)).

**One α solve** (`alphaEqn.H`):
1. **Controls of this call** (`:9–126`). The limiter `compressionLimiter` (≥ a small floor) and the time scheme: Euler or Crank–Nicolson weighting `cnCoeff` = 1/(1 + `ocCoeff`) for φ_CN (`:33–79`). On femtosecond steps the isotropic and shear compression parts are switched off for that call only (`:113–126`).
2. **Compression velocity** (`:80–196`):

   φ_c = c_α |φ|/|S_f|, limited to `compressionLimiter` |φ|/|S_f|

   - Optional isotropic (`icAlpha`) and shear (`scAlpha`) parts.
   - Optional thin-film limiter `sharpeningScheme enhancedLimiter` (`:145–195`; not used by any case).
   - The mesh-study case uses `cAlpha 2` and `compressionLimiter 0.5`, so the effective coefficient is min(2, 0.5) = 0.5.
3. **Interface band** (`compressionInterfaceBand`, on by default, `:197–253`). Compression acts only on faces next to a cell where α crosses 0.5, the same band as the surface tension. Elsewhere α(1 − α) > 0 from round-off would be sharpened into growing dips.
4. **Normal at the current interface:** φ_r = φ_c n̂_f, with n̂_f from the mixture's interface properties, recomputed at every α update (`:256–262`). It used to be built once at start-up, so a moving film was never re-sharpened.
5. **Bounded form** (`stockCompressionFlux`, on by default, `:264–279`). α is transported with φ_CN only, and the bounded term α(1 − α)φ_r is added to the high-order flux. The older form added φ_r to the transport flux, drove α up to 2.7 and lost 9 % of a drop's metal in 12 ns.
6. **Phase-change sources** (`alphaSuSp.H`). For each cell, from the mixture's `dgdt` (phase change, [04_phase_change.md](04_phase_change.md)) minus the compressibility part `dgdtComp`:
   - **Evaporation** (rate > 0): S_p −= rate/max(α, 1e-4). This is implicit, so α cannot go below 0.
   - **Condensation** (rate < 0): S_p += rate/max(1 − α, 1e-4) and S_u −= that. Bounded as α → 1.
   - **Explosive boiling**, when active: the conversion rate enters S_u explicitly (S_u −= ṁ/ρ₁) and is taken out of `dgdt` ([08_explosive_boiling.md](08_explosive_boiling.md)).
   - An optional ±`sourceMaxMag` clip.
7. **MULES** (`:282–532`).
   - **Predictor with `MULESCorr`** (skipped on steps Δt ≤ 1e-12 s, `:283–403`): an implicit upwind α equation with the sources.
   - Then `nAlphaCorr` corrections (one only on steps Δt ≤ 1e-12 s; `:405–526`). Each one:
     - builds the high-order flux, `fvc::flux(φ_CN, α, "div(phi,alpha)") + fvc::flux(−fvc::flux(−φ_r, α₂), α)`;
     - with `MULESCorr`, applies `MULES::correct` to the difference from the upwind flux;
     - otherwise calls `MULES::explicitSolve(geometricOneField(), α, φ_α, αφ, S_p, S_u + divU·min(α, 1), oneField(), zeroField())`, with φ_α = φ_CN in the bounded form. The branches without a velocity divergence (`:503–515` and three others) are never taken: `divU` always exists (Part 2, finding 2).
   - Optional reuse of the previous call's correction (`alphaApplyPrevCorr`, `:353–392`, `:528–534`).
8. **Clip** α to [0, 1] (`:519`). Then set αφ (`alphaPhi10`) and the mass flux ρφ = αφ(ρ₁ − ρ₂) + φρ₂.

## Notes

- **The explicit MULES solve divides the explicit source by (1/Δt − S_p).** So a cell with a strong implicit sink removes slightly less than S_u Δt. This is why the explosive-boiling metal balance is checked from the change of Σαρ₁V and not from the source (`check_explosive_balance.py`).
- **Tests** ([VERIFICATION.md §2.3](../VERIFICATION.md)):
  - metal volume of a static drop conserved to below 1e-6, and of an oscillating drop to 3e-5–5e-5 over 12 ns;
  - a moving film keeps its α profile;
  - the compression re-sharpens a 40 nm smeared layer (19 against 26 partly filled cells with and without `cAlpha`);
  - drop impact over 6 ns: metal change −7e-6 on 5.5 nm cells, −8e-5 on 11 nm cells and −8e-4 on the 49 × 15 nm cells of mesh C ([VERIFICATION.md §2.5](../VERIFICATION.md)).
- **Settings not re-tuned** since the compression was corrected: `cAlpha 2`, `compressionLimiter 0.5` and the band ([VERIFICATION.md §5](../VERIFICATION.md), open point 3).

---

# Part 2: implementation in full

Source read at the current branch head. Line numbers are those of the files as they stand. Constants: `SMALL` = 1e-15 and `GREAT` = 1e15 (OpenFOAM v2406, double precision).

## 2.1 Files, blocks and callers

| File / block | Lines | Called from | What it does |
|---|---|---|---|
| `compInterFoam.C`, PIMPLE loop | 1709–1725 | time loop | `mixture.correct()`, then `#include "compressibleAlphaEqnSubCycle.H"`, then `mixture.correct()` again |
| `compressibleAlphaEqnSubCycle.H` | 1–120 | above | sub-cycle loop, α clip, mixture density ρ |
| `alphaEqn.H` | 1–578 | the sub-cycle file (once per sub-cycle) | one α solve |
| `alphaScheme.H` | 1–60 | `alphaEqn.H:20` | reads the α convection scheme and the compression scheme name |
| `alphaSuSp.H` | 1–122 | `alphaEqn.H:281` | S_p, S_u, `divU`, the explosive-boiling metal balance |
| `rhofs.H` | 2 lines | `alphaEqn.H:536`, `pEqn.H:296` | ρ₁_f, ρ₂_f = `fvc::interpolate(rho1)`, `fvc::interpolate(rho2)` (the default `interpolationSchemes`, `linear` in all cases) |
| `createFields.H` | 115–126, 537–560, 704–747 | start-up | `dgdtComp`, `alphaPhi10` (read from disk on restart), the `alpha.metal` solver controls |

Number of α solves per time step = (PIMPLE outer iterations) × `nAlphaSubCycles`. Number of `mixture.correct()` calls per outer iteration = 2 + `nAlphaSubCycles` × (`nAlphaCorr` + 1 if the `MULESCorr` predictor runs, else the number of corrections). `mixture.correct()` recomputes the interface normals and curvature, the phase-change rates (`dgdt`) and the explosive-boiling rates ([04](04_phase_change.md)). So the sources of sub-cycle 2 use the `dgdt` left by the last update of sub-cycle 1.

## 2.2 All inputs

All from `system/fvSolution`, `solvers { "alpha.*" { … } }`, read as `mesh.solverDict(alpha1.name())`.

| Key | Read at | Default in code | Cases (mesh study, axisymmetric, column1D, galilean) | Effect |
|---|---|---|---|---|
| `nAlphaSubCycles` | `createFields.H:706` | 1 | 2 | sub-cycles per outer iteration |
| `nAlphaCorr` | `createFields.H:710` | 2 | 2 | MULES corrections per solve (forced to ≤ 1 when Δt ≤ 1e-12 s) |
| `nLimiterIter` | `createFields.H:714` (unused variable); MULES reads the same key itself | 3 | 3 | limiter iterations in MULES |
| `MULESCorr` | `createFields.H:718` | false | true | implicit upwind predictor + MULES correction (skipped when Δt ≤ 1e-12 s) |
| `alphaApplyPrevCorr` | `createFields.H:722` | false | true | reuse of the previous correction flux |
| `icAlpha` | `createFields.H:731` | 0 | 0 | isotropic compression share |
| `scAlpha` | `createFields.H:735` | 0 | 0 | shear compression |
| `cAlpha` | `interfaceProperties` (OpenFOAM) and `alphaScheme.H` | required by `interfaceProperties` | 2.0 | compression coefficient c_α |
| `compressionLimiter` | `alphaEqn.H:13` | 1.0 | 0.50 | cap on φ_c / (\|φ\|/\|S_f\|) |
| `sharpeningScheme` | `alphaEqn.H:147` | `standard` | `standard` | `enhancedLimiter` adds a thin-film limiter |
| `thinFilmCoeff` | `alphaEqn.H:152` | 0.0 | 0.0 | strength of that limiter |
| `compressionInterfaceBand` | `alphaEqn.H:204` | true | true (not set in the column1D cases: default) | compression only near the α = 0.5 crossing |
| `stockCompressionFlux` | `alphaEqn.H:274` | true | not set (default) | bounded α(1 − α) compression form |
| `sourceMaxMag` | `alphaSuSp.H:24` | `GREAT` (no clip) | not set | ± clip of the phase-change rate |
| solver, tolerance, `maxIter`, `minIter` | `alpha1Eqn.solve` | — | PBiCGStab, DILU, 1e-8, 100, 0 | linear solver of the `MULESCorr` predictor only |

From `system/fvSchemes`:

| Entry | Used at | Cases | Note |
|---|---|---|---|
| `ddt(alpha)` (falls back to `default`) | `alphaEqn.H:27` | `Euler` | only Euler and Crank–Nicolson are accepted |
| `div(phi,alpha)` | `alphaScheme.H:17`, `alphaEqn.H:426` | `Gauss vanLeer` | high-order α flux |
| `div(phirb,alpha)` | `alphaEqn.H:430, 432` | **not present → `default Gauss linear`** | the compression term |
| `div(phir,alpha)`, `div(phir,alpha.metal)`, `div(phi,alpha.metal)`, `div(phi,alpha.air)` | nowhere | present | never read (finding 3) |
| `ddt(rho,U)` | `alphaEqn.H:540` | `Euler` | chooses the ρφ formula |

Other inputs: `controlDict` Δt (through the 1e-12 s test) and the mixture fields `dgdt`, `dgdtComp` (set in `pEqn.H:365`), `explosiveVolumetricRate`, `rho1`, `rho2`, `nHatf`.

`relaxationFactors { fields/equations { "alpha.*" 0.5; } }` is present in all four cases but has **no effect**: no α field or equation is relaxed (`grep "\.relax("` finds only U, T, T_l and T_e).

## 2.3 Sub-cycle driver (`compressibleAlphaEqnSubCycle.H`)

1. `nAlphaSubCyclesForStep = nAlphaSubCycles` (`:7`). Not tied to the electron sub-cycles.
2. `advancedCapturingActive = useAdvancedCapturing && pInterfaceCapturing.valid()` (`:13`).
3. `talphaPhi1` starts as a reference to `alphaPhi10` (`:18`). `boundAlpha()` (`:20–26`): α = max(min(α, 1), 0), boundary update, α₂ = 1 − α.
4. **If `nAlphaSubCycles` > 1** (`:28–86`):
   - store Δt_total; set `alphaPhi1` = 0 and `rhoPhiSum` = 0;
   - loop `subCycle<volScalarField>(alpha1, n)`: OpenFOAM advances the time by Δt/n per pass and stores the old-time α once;
     - advanced capturing: `pInterfaceCapturing->correct()` (`:71`);
     - `boundAlpha()`; `#include "alphaEqn.H"`;
     - w = Δt_sub/Δt_total; `alphaPhi1 += w αφ`; `rhoPhiSum += w ρφ` (`:79–81`);
   - after the loop: `alphaPhi10 = alphaPhi1`, `rhoPhi = rhoPhiSum` (`:84–85`).
5. **Else** (`:87–96`): advanced-capturing update, `boundAlpha()`, one `alphaEqn.H`.
6. ρ = α ρ₁ + α₂ ρ₂, once (`:98`).
7. With advanced capturing and no sub-cycles, ρφ = αφ ρ₁_f + (φ − αφ) ρ₂_f (`:100–105`). With Euler this equals the formula already used in `alphaEqn.H:544` (same algebra), so it changes nothing.
8. Verbose report of the phase volumes and min/max (`:107–119`).

## 2.4 One α solve (`alphaEqn.H`), step by step

**Step 1: controls** (`:9–18`).
- λ = `compressionLimiter` (default 1.0), then λ = max(λ, `SMALL`).
- `limitCompression` = (λ < 1 − `SMALL`). With the cases' 0.5 it is true.

**Step 2: schemes** (`:20`, `alphaScheme.H`).
- `alphaScheme` = the second word of `div(phi,alpha)` = `vanLeer`.
- It is not one of {interfaceCompression, noInterfaceCompression, PLIC, PLICU, MPLIC, MPLICU}, so a default stream "Gauss interfaceCompression vanLeer c_α" is built (c_α = `alphaControls.cAlpha`, default `mixture.cAlpha()`).
- `compressionFluxSchemeName` = `interfaceCompression`. It is used only when `stockCompressionFlux` is off (finding 4).

**Step 3: time scheme** (`:22–67`).
- `femtosecondDeltaT` = (Δt ≤ 1e-12 s) (`:31`).
- Euler: `ocCoeff` = 0.
- Crank–Nicolson: fatal error if `nAlphaSubCycles` > 1 (`:41–47`). Otherwise `ocCoeff` comes from the scheme, but only on a restart (`alphaRestart`, true if `alphaPhi10` was read from disk) or after the first time step (`:49–58`).
- Any other scheme: fatal error (`:60–65`).
- `cnCoeff` = 1/(1 + `ocCoeff`) (`:67`). φ_CN = φ, or `cnCoeff` φ + (1 − `cnCoeff`) φ_old when `ocCoeff` > 0 and φ has a time index (`:69–78`).

**Step 4: compression velocity** (`:80–143`).
- φ_c = c_α |φ|/|S_f| (`mixture.cAlpha()`, the `interfaceProperties` value).
- If `limitCompression`: φ_c = min(φ_c, λ |φ|/|S_f|) (`:96–101`). With the case inputs, φ_c = min(2, 0.5) |φ|/|S_f| = 0.5 |φ|/|S_f|.
- Per-call copies `icAlphaStep`, `scAlphaStep` of `icAlpha`, `scAlpha`; both set to 0 when Δt ≤ 1e-12 s (`:114–132`).
- `icAlphaStep` > 0: φ_c = (1 − ic) φ_c + c_α ic |U|_f (`:134–138`).
- `scAlphaStep` > 0: φ_c += sc |Δ · (∇U)_sym,f| (`:140–143`).
- Both are 0 in all cases, so neither line runs.

**Step 5: thin-film limiter** (`:145–195`).
- `enhancedLimiter` and Δt > 1e-12 s: φ_c *= clip(1 − `thinFilmCoeff` · interpolate(min(α, α₂)), 0, 1).
- `enhancedLimiter` on a femtosecond step: skipped, with a verbose message.
- Any other name than `standard`: a warning, then nothing (`:185–195`).
- The cases use `standard`, so nothing happens.

**Step 6: interface band** (`:204–254`), on by default.
1. A cell field `compressionBand` = 0, zero-gradient on ordinary patches; processor and cyclic patches get their coupled type.
2. Each internal face whose two cells lie on different sides of α = 0.5 (test `α ≥ 0.5`, half-open) marks both cells 1.
3. On coupled patches, the local cell is marked if it and the neighbour value lie on different sides.
4. `correctBoundaryConditions()`, then φ_c *= `localMax` interpolation of the band. A face keeps its compression if either of its cells is marked; otherwise φ_c = 0.

**Step 7: compression flux** (`:262`). φ_r = φ_c n̂_f, with n̂_f = `mixture.nHatf()`. That is the face-normal flux of the interface normal, refreshed by every `mixture.correct()`.

**Step 8: transport flux** (`:273–279`). φ_α = φ_CN (bounded form, default) or φ_CN + φ_r (old form).

**Step 9: sources** (`alphaSuSp.H`, §2.5).

**Step 10: predictor** (`:283–403`), only if `MULESCorr` and Δt > 1e-12 s (`useMULESCorr`).
- Otherwise the cached correction `talphaPhi1Corr0` is cleared (`:288–293`), so a correction from an older predictor step is never reused after explicit steps.
- Matrix: Euler ddt(α) + upwind div(φ_α, α) − Sp(S_p + divU, α) − S_u = 0 (`:297–317`). There is no extra diagonal (comment `:319–323`).
- Solve with the `alpha.*` linear solver. If the solver reports "singular", α = α_old (`:327–338`).
- αφ = flux of the matrix (upwind) (`:350–351`).
- If `alphaApplyPrevCorr` and a cached correction exists (`:353–392`): `MULES::correct` with that flux; with divU it uses S_p and S_u = −S_p α, so the sources are not applied twice. Then αφ += the correction.
- Cache the upwind flux in `talphaPhi1Corr0` (`:397`). α₂ = 1 − α; `mixture.correct()` (`:399–402`). α is **not** clipped here (finding 6).

**Step 11: corrections** (`:405–526`).
- Count = `nAlphaCorr`, or min(`nAlphaCorr`, 1) when Δt ≤ 1e-12 s.
- For each correction, the high-order flux:
  - bounded form (`:420–434`): F = `fvc::flux`(φ_CN, α*, `div(phi,alpha)`) + `fvc::flux`(−`fvc::flux`(−φ_r, α₂, `div(phirb,alpha)`), α, `div(phirb,alpha)`), with α* = `cnCoeff` α + (1 − `cnCoeff`) α_old (= α with Euler). With `div(phirb,alpha)` = `Gauss linear`, the second term is φ_r α_f α₂_f, which vanishes where α = 0 or 1;
  - old form: F = `fvc::flux`(φ_α, α*, `compressionFluxSchemeName`).
- **With the predictor**: corr = F − αφ; keep α₁₀ = α. `MULES::correct`(α, F, corr, S_p, −S_p α) (`:450–461`). First pass: αφ += corr. Later passes: α = ½ α + ½ α₁₀, αφ += ½ corr (`:475–483`).
- **Without the predictor**: αφ = F; `MULES::explicitSolve`(α, φ_α, αφ, S_p, S_u + divU · min(α, 1)) (`:487–502`). MULES limits αφ and updates α in place.
- After each pass: α = clip(α, 0, 1), boundary update, α₂ = 1 − α, `mixture.correct()` (`:519–525`).

**Step 12: correction cache** (`:528–534`). If `alphaApplyPrevCorr` and the predictor ran in this call, `talphaPhi1Corr0` = αφ − (cached upwind flux), the correction actually applied, for the next call.

**Step 13: mass flux** (`:536–555`).
- With Euler `ddt(rho,U)`: ρφ = αφ (ρ₁_f − ρ₂_f) + φ_CN ρ₂_f.
- Otherwise, with `ocCoeff` > 0, αφ is first un-blended: (αφ − (1 − `cnCoeff`) αφ_old)/`cnCoeff`. Then ρφ uses φ.
- ρ is **not** set here (`:557–563`); see §2.3 step 6.

## 2.5 Sources (`alphaSuSp.H`)

1. S_p = 0, S_u = 0 (units 1/s) (`:4–22`). `sourceMaxMag` (default `GREAT`) (`:24`).
2. `explosiveRate` = `mixture.explosiveVolumetricRate()`; `explosiveActive` = `mixture.explosiveActive()` (`:42–43`).
3. For each cell (`:48–89`):
   - g = `dgdt`; if explosive boiling is active: g −= r_exp and S_u −= r_exp (explicit sink) (`:50–55`);
   - rate = g − `dgdtComp` (`:59`). Sign convention: rate > 0 removes metal;
   - if `sourceMaxMag` < `GREAT`: rate = clip(rate, ±`sourceMaxMag`) (`:61–64`);
   - rate > 0: S_p −= rate/max(α, 1e-4) (`:73–77`). The source S_p α = −rate at α ≥ 1e-4 and goes to 0 with α;
   - rate < 0: c = rate/max(1 − α, 1e-4); S_p += c; S_u −= c (`:78–88`). The source S_u + S_p α = −rate (1 − α)/max(1 − α, 1e-4) > 0 and goes to 0 as α → 1. With explosive boiling, −c is also stored in `suPhaseChange` for the balance.
4. divU = ∇·φ_CN (plus the mesh flux on a moving mesh) (`:92–97`). It is always built, so `divU.valid()` is always true (finding 2).
5. Explosive metal balance (`:106–122`), only with explosive boiling and on the final outer iteration: Σ[(S_p + divU) α + `suPhaseChange`] ρ₁ V, times Δt_sub, added to `explosiveOtherSource` (reset to 0 each time step, `compInterFoam.C:1697`).

`dgdtComp` comes from the pressure equation of the previous outer iteration (or of the previous step on the first one) (`pEqn.H:319, 365`; [07](07_momentum_pressure.md)).

## 2.6 Safeguards

| Where | What | Kind |
|---|---|---|
| `alphaEqn.H:17` | λ ≥ `SMALL` | clamp |
| `:41–47` | Crank–Nicolson with sub-cycles | fatal error |
| `:60–65` | ddt scheme other than Euler or Crank–Nicolson | fatal error |
| `:185–195` | unknown `sharpeningScheme` | warning, then ignored |
| `:327–338` | singular predictor solve → α = α_old | fallback |
| `:519` | α clipped to [0, 1] after every correction | clip (metal created or destroyed is not reported here) |
| `compressibleAlphaEqnSubCycle.H:20–26` | α clipped before every sub-cycle | clip |
| `alphaSuSp.H:61–64` | ± `sourceMaxMag` | optional clip, off |
| `alphaSuSp.H:76, 81` | divisors ≥ 1e-4 | floor |

## 2.7 Findings

1. **On every step with Δt ≤ 1e-12 s the scheme is explicit MULES with one correction. In the cases this is most or all of the run.** On those steps `MULESCorr` is skipped and `nAlphaCorr` is cut to 1 (`:285`, `:405–408`), so `MULESCorr true`, `nAlphaCorr 2` and `alphaApplyPrevCorr true` in `fvSolution` do nothing. Where the cases sit:
   - `column1D_laser_TTM`: `maxDeltaT` 1e-14. Always in the explicit branch.
   - `column1D_galilean_test`: `maxDeltaT` 1e-12, and the test is ≤. Always explicit, so the Galilean check covered the explicit path only.
   - 2-D cases run with `tools/run_case.sh`: stage 1 (Δt ≤ 10 fs) and stage 2 (default `MAXDT2` 1e-12) are always explicit. Only stage 3 (after 1 ns, `MAXDT3` 2.5e-12) uses the predictor and two corrections, and only on steps where Δt actually exceeds 1 ps.
   
   So the α scheme changes at about 1 ns. Not an error in itself (explicit MULES is stable under `maxAlphaCo` 0.5), but the documented settings describe the late-time scheme only. Which branch the drop benchmarks in [VERIFICATION.md](../VERIFICATION.md) used depends on their time step [UNCERTAIN: not checked].
2. **Dead branches.** `divU` is always constructed (`alphaSuSp.H:92`), so the four "no divU" branches (`alphaEqn.H:313–317`, `:376–388`, `:462–473`, `:503–515`) never run. Harmless.
3. **The `fvSchemes` entries named "compression flux" are never read.** The cases set `div(phir,alpha)` and `div(phir,alpha.metal)` to `Gauss interfaceCompression // compression flux`. The code asks for `div(phirb,alpha)`, which is absent, so it gets `default Gauss linear`. Linear interpolation is the usual choice for this term in OpenFOAM's interFoam family [UNCERTAIN: from memory of the tutorials], and the bounded α_f(1 − α_f) form is what the code comments describe. So the behaviour is probably as intended, but the case comments are misleading: editing those lines changes nothing. `div(phi,alpha.metal)` and `div(phi,alpha.air)` are not read either.
4. **The old compression form would not use interfaceCompression.** With `stockCompressionFlux off`, `fvc::flux(..., compressionFluxSchemeName)` looks up a `divSchemes` entry named `interfaceCompression`. None exists, so `default Gauss linear` is used [UNCERTAIN: based on OpenFOAM's `divScheme(name)` fallback to `default`; not run]. Inactive in all cases.
5. **The band needs an α = 0.5 crossing.** A smeared region whose α stays below 0.5 everywhere (a thin ligament or a small drop smeared below 0.5), or the outer tail of a smeared interface more than one cell from the crossing, gets no compression and cannot be re-sharpened. The comment's reason for the band (bulk dips) is real; the cost has not been measured.
6. **The predictor result is not clipped before `mixture.correct()`** (`:399–402`). The clip at `:519` follows in every correction pass, so this matters only with `nAlphaCorr 0`. Not used by any case.
7. **`cAlpha 2.0` has no effect above 0.5.** The effective coefficient is min(c_α, λ) = 0.5. Lowering `cAlpha` below 0.5 would change results; raising it would not. (Also stated in Part 1.)
8. **`relaxationFactors` for `alpha.*` are not applied** (§2.2). Harmless; the entries could mislead.
9. **`mixture.correct()` runs many times per outer iteration** (§2.1): with the case settings, 2 + 2 × 3 = 8 above 1 ps and 2 + 2 × 1 = 4 below. Each call recomputes the phase change and the explosive-boiling rates. Whether a repeated call accumulates any counter (for example a converted-mass total) is checked in [04](04_phase_change.md) and [08](08_explosive_boiling.md) [UNCERTAIN until then].

## 2.8 Confidence check

| Claim | Confidence | Why |
|---|---|---|
| Steps 1–13 and §2.5 match the code | High | read line by line |
| Δt ≤ 1e-12 s switches to explicit MULES with one correction; the cases' stages fall in it as listed | High | code `:31, :285, :405–408`; `controlDict` and `run_case.sh:22, 64–73` |
| `div(phirb,alpha)` falls back to `default Gauss linear` | High | not present in any case `fvSchemes`; OpenFOAM uses `default` for a missing entry |
| Linear is the usual choice for that term | Medium | from memory of OpenFOAM tutorials |
| Processor patches of `compressionBand` take the coupled type | Medium | OpenFOAM's patch-field factory overrides a non-constraint type on constraint patches; not run here |
| MULES reads `nLimiterIter` from the solver dictionary itself | Medium | OpenFOAM v2406 MULES source from memory |
| Effect of findings 1 and 5 on results | Low | not measured; OpenFOAM is not installed in this container |
