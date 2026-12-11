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

1. **Ramp** (`:700–708`). Optional switch-on over `recoilRampSteps` steps. Femtosecond cases without the entry get no ramp (factor 1 from the first step).
2. **Constants** (`:710–745`):
   - the temperature limit is `mixture.closureTemperatureLimit()`, the same as the saturation pressure;
   - R_s comes from `phaseChangeCoeffs.gasConstant`, so recoil and evaporation agree;
   - the Knight factor is c_r/β, scaled by `pressureScale`.
3. **For each cell** (`:785–930`). The recoil is set to 0 unless every gate passes:
   - `alphaMin` ≤ α ≤ `alphaMax` (femtosecond defaults: 0 and 1);
   - α ≥ `metalAlphaCutoff`: enough metal for a surface;
   - T_active = min(T_l, T_limit) ≥ T_melt. Recoil acts wherever evaporation removes mass, from the melting point up (`:763–771`);
   - |j_net| > `massRateEps`.

   Then:
   - p_r = (c_r/β) · `pressureScale` · j_net · √(2π R_s T_active);
   - optionally multiplied by a linear α ramp across the window (`scaleRecoilMax`);
   - multiplied by `confinedVapourFactor` on surfaces facing the glass. It is 1 in the cases: the trapped-vapour pocket replaces it ([06_vapour_pocket.md](06_vapour_pocket.md));
   - bounded by `maxRecoilPressure` (5 GPa), counting the cells that were clamped;
   - multiplied by the ramp factor.
4. **Optional limiters**, all off by the femtosecond defaults:
   - smoothing over neighbours (`recoilSmoothCoeff`, `recoilSmoothIters`, `:942–985`);
   - a per-step rate limit (`recoilMaxDelta`, `:990–1017`);
   - relaxation against the previous step (`recoilRelax`, `:1018–1030`).
5. **Diagnostics** (`:1031–1150`): global counts of interface cells, cells with flux and hot cells, and the largest flux and temperatures. They are reduced over processors and logged in verbose mode.
6. **Trapped-vapour pocket** (`:1155` onwards). On glass-side surface cells the pocket pressure replaces the recoil where it is larger: p = max(p_r, p_pocket) ([06_vapour_pocket.md](06_vapour_pocket.md)).

## Notes

- **The recoil is bounded by the saturation pressure at the closure limit.** At the 10,000 K default it cannot exceed 0.54 × 1.30 GPa = 0.70 GPa, so the 5 GPa bound never acts. With `criticalEndpoint` the bound is 0.54 p_c.
- **On the gap side** (the free surface facing the receiver) the recoil pushes the film towards the glass. On the glass side the trapped vapour pushes it away. The net launch comes from the difference ([06_vapour_pocket.md](06_vapour_pocket.md)).
- **Tests** ([VERIFICATION.md §2.2](../VERIFICATION.md)):
  - recoil equals 0.54 p_sat in every recoil cell (ratio 0.9989; the 0.1 % is the gas constant, 173.7 against 174 J/(kg K) before the constant was unified);
  - the force balance on the film: the time integral of the logged forces against the change of the film momentum is 0.969 (L2) and 0.977 (L3) over 2–315 ps.
- **Defect fixed earlier** (VERIFICATION §4): the recoil used to be applied at half strength, because the linear face average gave each of the two interface faces half of a pressure that sits in one cell. The face value now comes from the larger neighbour (`recoilFaceInterpolation localMax`, in `UEqn.H`).
