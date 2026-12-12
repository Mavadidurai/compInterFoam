# 5. Recoil pressure

Source at commit `4fbae97`. File: `src/advancedInterfaceCapturing.C`, function `calculateRecoilPressure()` (`:631` onwards; the free-surface recoil is the part before the pocket block at about `:1155`). Inputs: `advancedInterfaceCapturing` in `system/controlDict`. Equations: [MODEL.md §5.3](../MODEL.md).

## What it computes

The pressure that evaporating metal exerts on its own surface, the free-surface Knudsen-layer recoil:

p_r = c_r p_sat(T) = (c_r/β) j_net √(2π R_s T)

- c_r = `recoilCoefficient`, 0.54 (Anisimov 1968; Knight 1979).
- β is the evaporation coefficient and j_net the Hertz–Knudsen flux of [04_phase_change.md](04_phase_change.md).

Writing it through j_net makes recoil and evaporation use the same flux and the same temperature. The field `recoilPressure` is then applied as an interface traction p_r ∇α in the momentum equation ([07_momentum_pressure.md](07_momentum_pressure.md)).

## Algorithm

Called before the momentum predictor and in every pressure corrector ([00_solver_loop.md](00_solver_loop.md), steps 6.7 and 6.9).

1. **Time gate and ramp** (`:648–711`). Recoil is 0 after `laserEndTime` + 50 ps (`:650–664`). Optional switch-on over `recoilRampSteps` steps (`:701–711`). Optional switch-on over `recoilRampSteps` steps. Femtosecond cases without the entry get no ramp (factor 1 from the first step).
2. **Constants** (`:719–752`):
   - the temperature limit is `mixture.closureTemperatureLimit()`, the same as the saturation pressure;
   - R_s comes from `phaseChangeCoeffs.gasConstant`, so recoil and evaporation agree;
   - the Knight factor is c_r/β, scaled by `pressureScale`.
3. **For each cell** (`:804–925`). The recoil is set to 0 unless every gate passes:
   - `alphaMin` ≤ α ≤ `alphaMax` (femtosecond defaults: 0 and 1);
   - α ≥ `metalAlphaCutoff`: enough metal for a surface;
   - T_active = min(T_l, T_limit) ≥ T_melt. Recoil acts wherever evaporation removes mass, from the melting point up (`:773–780`);
   - |j_net| > `massRateEps`.

   Then:
   - p_r = (c_r/β) · `pressureScale` · j_net · √(2π R_s T_active);
   - (`scaleRecoilMax` does not scale the recoil itself; it only scales the bound below by a linear α ramp);
   - multiplied by `confinedVapourFactor` on surfaces facing the glass. It is 1 in the cases: the trapped-vapour pocket replaces it ([06_vapour_pocket.md](06_vapour_pocket.md));
   - bounded by min(`recoilMax`, `maxRecoilPressure`) **only if `clampRecoil` is on**. It is off in all cases, so no bound is applied;
   - multiplied by the ramp factor.
4. **Limiters:**
   - smoothing over neighbours (`recoilSmoothCoeff`, `recoilSmoothIters`, `:952–990`): off (femtosecond default);
   - a per-step rate limit (`recoilMaxDelta`, `:992–1019`): off (femtosecond default);
   - relaxation against the field at the start of the step (`recoilRelax`, `:1021–1033`): **on, 0.7 in all four cases** (Part 2, finding 2).
5. **Diagnostics** (`:1035–1150`): global counts of interface cells, cells with flux and hot cells, and the largest flux and temperatures. They are reduced over processors and logged in verbose mode.
6. **Trapped-vapour pocket** (`:1161` onwards, 2-D cases only). On glass-side surface cells the pocket pressure replaces the recoil where it is larger: p = max(p_r, p_pocket) ([06_vapour_pocket.md](06_vapour_pocket.md)).

## Notes

- **The recoil is bounded by the saturation pressure at the closure limit.** At the 10,000 K default it cannot exceed 0.54 × 1.30 GPa = 0.70 GPa. The 5 GPa bound is not applied anyway (`clampRecoil false`). With `criticalEndpoint` the bound is 0.54 p_c.
- **On the gap side** (the free surface facing the receiver) the recoil pushes the film towards the glass. On the glass side the trapped vapour pushes it away. The net launch comes from the difference ([06_vapour_pocket.md](06_vapour_pocket.md)).
- **Tests** ([VERIFICATION.md §2.2](../VERIFICATION.md)):
  - recoil equals 0.54 p_sat in every recoil cell (ratio 0.9989; the 0.1 % is the gas constant, 173.7 against 174 J/(kg K) before the constant was unified);
  - the force balance on the film: the time integral of the logged forces against the change of the film momentum is 0.969 (L2) and 0.977 (L3) over 2–315 ps.
- **Defect fixed earlier** (VERIFICATION §4): the recoil used to be applied at half strength, because the linear face average gave each of the two interface faces half of a pressure that sits in one cell. The face value now comes from the larger neighbour (`recoilFaceInterpolation localMax`, in `UEqn.H`).

---

# Part 2: implementation in full

Source read at the current branch head. File `src/advancedInterfaceCapturing.C` (2,030 lines) and its header (160 lines). The pocket part of `calculateRecoilPressure()` is in [06 Part 2](06_vapour_pocket.md).

## 2.1 Functions and callers

| Function | Lines | Called from | Does |
|---|---|---|---|
| constructor | 52–592 | `createFields.H:755` if `useAdvancedInterfaceCapturing` (default true; not set in the cases, so on) | reads and checks the inputs (§2.2); restores the pocket state from `<time>/uniform/vapourPocket` |
| `updateGlassSideSurface()` | 593–606 | pocket block | ∇α (scheme `grad(alphaConfinedVapour)`, i.e. `default Gauss linear`), the direction d̂ and `filmMinHeight` |
| `isGlassSideSurfaceCell(i)` | 607–629 | pocket block | (∇α · d̂ < 0) and (x · d̂ > `filmMinHeight`) |
| `calculateRecoilPressure()` | 631–1923 | `compInterFoam.C:1821` (before the momentum predictor), `:1846` (every pressure corrector), and `correct()` | §2.3, then the pocket |
| `correct()` | 1924–2024 | `compressibleAlphaEqnSubCycle.H:71, 91` (start of every α sub-cycle) | `calculateRecoilPressure()`, α boundary update, verbose report |
| `write()` | 2025–2028 | `compInterFoam.C:2066` on write steps | writes `recoilPressure` |

So `calculateRecoilPressure()` runs, per outer iteration: `nAlphaSubCycles` (2) times inside the α sub-cycles, once before the momentum predictor, and once per pressure corrector.

## 2.2 All inputs (`controlDict`, sub-dictionary `advancedInterfaceCapturing`)

| Key | Read at | Default | Cases | Note |
|---|---|---|---|---|
| `femtosecondCase` (top of `controlDict`) | `:132–138` | Δt at start ≤ 5e-12 s | not set → true (Δt 1e-15; a stage-3 restart at 2.5e-12 is also ≤ 5e-12) | controls the defaults below |
| `meltingTemperature`, `vaporTemperature` | `:242–243` | mixture T_melt, T_vapor | not set | diagnostics only |
| `maxPhysicalTemperature` | `:244–263` | `GREAT` | 10000 | here only checked > T_melt; the limit used is the mixture's (`closureTemperatureLimit`), which reads the same key |
| `phaseChangeTempOffset` | `:265–294` | 0 | 0 | diagnostics only (`:773`, `:1113`) |
| `pressureScale` | `:296–330` | 1 | commented out | multiplies the recoil; pressure or no dimensions accepted |
| `recoilMax`, `maxRecoilPressure` | `:331–345` | 1e8, then the smaller of the two | 5e9, 5e9 | used only with `clampRecoil` |
| `recoilTempOffset` | `:350–355` | — | not set | warning: no effect |
| `clampRecoil` | `:356–360` | false | false | fatal if on with `recoilMax` ≤ `SMALL` |
| `scaleRecoilMax` | `:361–366` | false | false | scales only the clamp |
| `recoilRelax` (legacy `relaxFactor`, warning) | `:373–387` | 1 | **0.7** | clipped to [0, 1] |
| `alphaMin`, `alphaMax` | `:388–389` | 0.001, 1 (femtosecond: 0, 1 if not given) | 0.01, 1 | warning if `alphaMin` > mixture `alphaMin`; fatal if `alphaMin` ≥ `alphaMax` |
| `massRateEps` | `:390–394` | 1e-12 | 1e-15 | ≥ 0 |
| `metalAlphaCutoff` | `:437–441` | 0.01 | not set | |
| `recoilRampSteps` | `:442–447` | 1 (femtosecond: ramp off if not given) | not set | |
| `recoilMaxDelta` [Pa/s] | `:449–453` | 0 (femtosecond: 0 if not given) | not set | |
| `recoilSmoothCoeff`, `recoilSmoothIters` | `:454–464` | 0, 0 | not set | |
| `boltzmannConstant`, `vaporParticleMass` | `:501–550` | 1.380649e-23, 7.95e-26 | not set | used only if the mixture gas constant ≤ `SMALL` (never: it is required) |
| `momentumAccommodationCoeff` | `:551–565` | 1.0 | 1.0 | fatal outside [0, 1] |
| `recoilCoefficient` | `:566–576` | 0.54 | 0.54 | fatal outside (0, 1] |
| `confinedVapourFactor`, `confinedVapourDirection` | `:791–797` (every call) | 1, (0 1 0) | 1, (0 1 0) in 2-D; not set in 1-D | factor ≠ 1 multiplies the recoil on glass-side cells |
| `laserEndTime` (top level) | `:650` (every call) | `GREAT` | 5e-8 (2-D), 2e-10 (1-D) | recoil 0 after it + 50 ps |
| `model kinetic_theory`, `stickingCoeff 0.18` | — | — | present | **not read** here (`stickingCoeff` only by the CSV tracker, `compInterFoam.C:371`); β comes from `phaseChangeCoeffs.evaporationCoeff` |

From the mixture: j (`phaseChangeMassFlux`), β, R_s, T_melt, `closureTemperatureLimit()`. Temperature: T_l if registered, else T.

## 2.3 `calculateRecoilPressure()`, recoil part, step by step

1. Temperature field T_l (or T) (`:633–643`).
2. If t > `laserEndTime` + 50 ps: recoil = 0, reset the relaxation cache and the ramp, return (`:650–664`).
3. Size check of T, j, α against the mesh (fatal) (`:666–686`).
4. **Relaxation reference** (`:693–699`): when the time index differs from the stored one, copy the current recoil field into `previousRecoilPressure_`.
5. Ramp: `rampProgress` += 1/`recoilRampSteps` up to 1; the factor applies only if < 1 (`:704–711`). With the cases, 1 from the first call.
6. Recoil = 0 everywhere (`:713`). Constants (`:722–752`): T_lim; R_s = mixture gas constant; K = `recoilCoefficient`/β (0 if β ≈ 0); K_s = `pressureScale` · K.
7. **Per cell** (`:804–925`), with α the cell's metal fraction:
   - α < `alphaMin` (or > `alphaMax` when < 1): 0;
   - α < `metalAlphaCutoff`: 0;
   - T_act = min(max(T, 0), T_lim); T_act < T_melt: 0;
   - |j| ≤ `massRateEps`: 0;
   - p = `momentumAccommodationCoeff` · K_s · j · √(2π R_s T_act). Since j = β p_sat(T_eff)/√(2π R_s max(T_eff, 1)) with the same T_eff = T_act, p = 0.54 p_sat(T_act) exactly (for T_act ≥ 1 K);
   - glass-side factor if `confinedVapourFactor` ≠ 1;
   - clamp (only with `clampRecoil`).
8. Ramp factor if < 1 (`:927–933`). Clamp warning (`:935–950`).
9. Smoothing (`:952–990`), rate limit (`:992–1019`): off.
10. **Relaxation** (`:1021–1033`): p = r p + (1 − r) p_ref, r = `recoilRelax` = 0.7.
11. Diagnostics, reduced over processors, verbose log (`:1035–1150`).
12. Pocket block (`:1161–1920`), see [06 Part 2](06_vapour_pocket.md).
13. Boundary update of `recoilPressure` (`:1922`).

## 2.4 Findings

1. **The recoil sits only in the cells that received the interface area in the phase-change model** (j ≠ 0 only there: [04 Part 2 §2.4](04_phase_change.md)). One cell per interface face, normally the metal-side cell. The face value then comes from `localMax` in `UEqn.H`/`pEqn.H` ([07](07_momentum_pressure.md)).
2. **`recoilRelax 0.7` is active, and its reference is reset more often than once per step.**
   - The comment at `:688–692` says the reference is frozen once per time step. It is reset whenever the time index changes. Inside an α sub-cycle OpenFOAM gives the time its own sub-cycle index [Medium confidence: from OpenFOAM's `Time::subCycle`, which sets the index to (index − 1) × n and counts up], and `correct()` calls this function there. So with 2 sub-cycles the reference is reset at sub-cycle 1, sub-cycle 2 and again at the main call, in every outer iteration.
   - Effect: the relaxed recoil follows the new value faster than r = 0.7 per step implies. The relaxation is a lag of a fraction of a step either way, and it keeps the time integral (the weights 0.7 Σ 0.3^k sum to 1), so the impulse is not changed. The case comment "between iterations" is not what it does: it blends with the start-of-step field.
   - The reference also holds last step's pocket pressure on glass-side cells, so 0.3 of it carries into the next step's relaxed value before the pocket `max` is applied again.
3. **The 5 GPa bound is not applied** (`clampRecoil false`), and not needed: p ≤ 0.54 p_sat(10,000 K) = 0.70 GPa.
4. **Unused inputs in this dictionary:** `model`, `stickingCoeff` (β is read from `phaseChangeCoeffs`), `meltingTemperature`/`vaporTemperature`/`phaseChangeTempOffset` (diagnostics only), and `maxPhysicalTemperature` is used through the mixture, not through this class's copy. Editing `stickingCoeff` here changes only the CSV column.

## 2.5 Confidence check

| Claim | Confidence | Why |
|---|---|---|
| §2.2–2.3 match the code | High | read line by line |
| p = 0.54 p_sat(T_act) exactly | High | algebra of `:882–883` with the mixture's j formula, same T_eff and R_s |
| The relaxation reference resets inside the α sub-cycles | Medium | depends on OpenFOAM's sub-cycle time index, from memory of `Time::subCycle` |
| The impulse is unchanged by the relaxation | High for a constant input; Medium in general | geometric weights sum to 1; the extra resets only shorten the lag |
