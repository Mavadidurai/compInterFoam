# 2a. `TEqn.H`: gas temperature and gas–metal heat flux, line by line

Source at commit `4fbae97` (`src/` unchanged since). File: `src/TEqn.H` (1,116 lines). It is `#include`d in the main loop before every `ttm.solve(...)` call ([00a](00a_main_program_and_fields.md), D5.5–D5.6), so it runs once per thermal-coupling iteration and again in each latent-heat iteration.

## What it does

`TEqn.H` has two jobs.

1. **Solve the mixture temperature T** where the gas is. T is the field the phase thermo uses. In mostly-metal cells T is then set to the lattice temperature T_l.
2. **Compute `gasMetalHeatFlux` q_gas** [W/m³ of cell]. This is the heat the metal gives to the gas in interface cells. The lattice equation removes exactly this ([02](02_two_temperature.md), §2.6). The gas equation has already received it.

The physics of the exchange coefficient is in [09](09_gas_metal_exchange.md). Here is every step, key and limiter as coded.

## Algorithm, in code order

**1. Switches and bounds** (`:13–60`).
- `controlDict.femtosecondShot` (false). It only disables the coefficient form of the flux cap (step 4); see finding 3.
- `controlDict.enableTClamp`: **fatal** if true. That option was removed.
- T_min = max(`controlDict.minT` (0), SMALL); T_max = `controlDict.maxT` (GREAT). The cases set 200 and 50,000 K.
- `controlDict.thermalFluxRelax` (1.0, so no relaxation), limited to [0, 1]. The cases set 0.15.

**2. Raw exchange coefficient** (`:66–69`). h ← `ttm.gasMetalExchangeCoeffField()` ([02](02_two_temperature.md) §2.7). A copy is made for limiting.

**3. Gas heating by the laser: decision** (`:72–100`). It is on only if `twoTemperatureProperties.applyGasLaserHeating` (false) **and** the laser's `gasAbsorptionCoeff` > 0. If only the first holds, a warning is given (verbose). It is off in all cases.

**4. Coefficient bounds** (`:102–165`).
- h_min = `minGasMetalExchangeCoeff`: read from `twoTemperatureProperties`, falling back to `controlDict`, default 0.
- h_max = `maxGasMetalExchangeCoeff`: the same lookup, default GREAT.
- If SMALL < h_max < GREAT: h ← clamp(h, h_min, h_max), with a log note once if the cap acts. Otherwise h ← max(h, h_min).
- The cases set h_min = 1e6 and h_max = 5e8 W/(m³ K).

**5. Flux-cap input** (`:167–180`). q_cap = `twoTemperatureProperties.maxGasMetalHeatFlux` (−1, off), in W/m². The coefficient form of the cap is used if q_cap > 0 and not `femtosecondShot`. The cases set 5e8.

**6. Masks** (`:187–354`).
- Floors: `metalFractionFloor` (1e-6; cases 1e-9), `metalAmbientBlendWidth` (1e-3), `gasFractionFloor` (= metal floor).
- Gas mask g = clamp(α₂, 0, 1). Gas capacity mask = max(g, gas floor).
- Active mask: a ramp over [floor − w, floor] (as in [02](02_two_temperature.md) §2.1), limited to [0, 1].
- **Interface mask** I_c = 1 if:
  - `interfaceMetalLowerBound` (= floor) ≤ α ≤ `interfaceMetalUpperBound` (1) + max(SMALL, floor), **and**
  - \|∇α\| ≥ `interfaceGradientCutoff` (SMALL).

  In practice this is every cell with α ≥ the floor and a non-zero α gradient, including full-metal cells next to the interface.
- Verbose only: the cooling rate of max T_l (`:262–296`).

**7. Restrict to the interface** (`:358`). h ← I_c · h. This is applied **after** step 4, so the floor h_min survives in every interface-mask cell (finding 1).

**8. Interface thickness** δ = V/(\|∇α\| V), or V/V^(2/3) where \|∇α\|V ≤ SMALL (`:361–401`).

**9. Coefficient flux cap** (`:408–444`), only with q_cap > 0 and not `femtosecondShot`:
- h_capmax = (q_cap/max(\|T_l − T\|, 1 K))/δ;
- h ← min(h, h_capmax).

This uses the real temperature difference, not 1 K.

**10. Gas heat capacity** (`:446–516`).
- C_v ← max(C_v,gas, `CvGasFloor` (1)); ρ ← max(ρ_gas, `rhoGasFloor` (1e-6));
- C_vol = α₂ ρ C_v;
- C_vol,lim = max(C_vol, gas capacity mask · `CvolGasFloor` (default ρ_floor · C_v,floor = 1e-6)).

**11. Bound T** to [T_min, T_max] ("pre-solve", `:518–527`).

**12. Thermal Courant limiter** (`:530–605`). With `controlDict.maxThermalCourant` limited to [0, 1] (default 1, which disables it; the cases set 0.5):
- Co_th = h Δt/max(C_vol,lim, SMALL);
- limiter = clamp(Co_max/(Co_th + SMALL), 0, 1), applied only where α₂ > `thermalLimiterAlphaMin` (1e-6);
- h ← limiter · h.

**13. Relaxation with the previous flux** (`:607–698`), only if `thermalFluxRelax` < 1:
- ΔT = max(\|T_l − T\|, `temperatureDifferenceFloor`). The floor defaults to 10 K and may be given as a temperature or dimensionless (other dimensions are **fatal**). The cases set 10.
- h_prev = q_gas,prev/ΔT, clamped to [h_min, h_max] and to the flux cap, then multiplied by I_c;
- h ← f h + (1 − f) h_prev (f = 0.15 in the cases), then capped again.

q_gas,prev is the field from the previous `TEqn.H` call: the previous outer iteration, or the previous step. It is `READ_IF_PRESENT`, so it survives a restart.

**14. Final coefficient** h_r ← h, capped again (`:700–714`).

**15. Gas energy equation** (`:716–811`):
- Continuity residual e = ∂C_vol,lim/∂t + ∇·(interpolate(C_vol,lim) φ). **Only its negative part** is kept (`:733–740`), to keep the matrix diagonally dominant in nearly empty cells.
- Bound T ("pre-assembly"), then:

  ∂(C_vol,lim T)/∂t + ∇·(C_vol,lim φ T) − Sp(min(e, 0), T) − ∇·(κ_eff ∇T) + h_r T = h_r T_l + fvOptions

  κ_eff is the transport model's `kappaEff()`, the mixture conductivity ([11](11_transport_model.md)).
- With gas laser heating (step 3), add V · m_gas · Q_laser, where m_gas = 1 in cells with α < cut-off and a non-zero α gradient.
- Relax, constrain, solve. In the final PIMPLE iteration, if no `TFinal` solver is defined, the `T` solver settings are used.
- Correct fvOptions; bound T ("post-solve").

**16. Metal projection** (`:833–888`).
- Keep the post-solve gas temperature T_s for the flux.
- Blend T ← (1 − m₉) T + m₉ T_l, where m₉ ramps from 0 to 1 over α ∈ [0.9 − w, 0.9] (w = 1e-3). With the cases' w this is close to a step at α = 0.9.
- Bound T ("post-metal").

**17. Raw flux** q = h_r (T_l − T_s) (`:890–903`), with a copy q₀ kept.

**18. Flux limiters** (`:905–1041`):
1. Per cell (and per boundary face), with cap = max(C_vol,lim, VSMALL):
   - max heating = cap (T_max − T)/Δt;
   - max cooling = cap (T − T_min)/Δt;
   - q clamped into [−cooling, heating].

   Δt is guarded by max(Δt, VSMALL). There is a verbose warning if Δt < 1e-15.

   T here is the field *after* the metal projection, so in metal cells it is T_l (finding 4).
2. If `maxGasHeatingRate` > 0 (default −1, off): \|q\| ≤ `maxGasHeatingRate` · cap, a temperature rate limit.
3. If q_cap > 0: the surface flux q δ is clamped to ±q_cap, then q = (q δ)/δ. This applies even with `femtosecondShot`.

**19. Feedback of the cuts** (`:1043–1078`). The implicit solve already gave the gas q₀. Every cut is fed back:

  T ← T + (q − q₀) Δt / cap,

in cells and on boundary faces. The gas therefore keeps only what the lattice will lose.

**20. Output** (`:1080–1084`). `gasMetalHeatFlux` ← q (W/m³ of cell, positive from metal to gas). A verbose surface-flux summary follows.

**21. `mixture.correct()`** (`:1113`) updates the thermophysical state from the new T.

## All inputs

| Dictionary | Key | Default | Cases |
|---|---|---|---|
| `controlDict` | `femtosecondShot` | false | not set |
| `controlDict` | `enableTClamp` | false (true is **fatal**) | not set |
| `controlDict` | `minT`, `maxT` | 0 (→ SMALL), GREAT | 200, 50,000 |
| `controlDict` | `thermalFluxRelax` | 1 | 0.15 |
| `controlDict` | `maxThermalCourant` | 1 (off) | 0.5 |
| `controlDict` | `thermalLimiterAlphaMin` | 1e-6 | not set |
| `controlDict` (fallback) and `twoTemperatureProperties` | `minGasMetalExchangeCoeff`, `maxGasMetalExchangeCoeff` | 0, GREAT | 1e6, 5e8 W/(m³ K) |
| `twoTemperatureProperties` | `applyGasLaserHeating` | false | not set |
| `twoTemperatureProperties` | `maxGasMetalHeatFlux` | −1 (off) | 5e8 W/m² |
| `twoTemperatureProperties` | `metalFractionFloor`, `metalAmbientBlendWidth`, `gasFractionFloor` | 1e-6, 1e-3, = floor | 1e-9, not set, not set |
| `twoTemperatureProperties` | `interfaceGradientCutoff`, `interfaceMetalLowerBound`, `interfaceMetalUpperBound` | SMALL, floor, 1 | not set |
| `twoTemperatureProperties` | `CvGasFloor`, `rhoGasFloor`, `CvolGasFloor` | 1, 1e-6, 1e-6 | not set |
| `twoTemperatureProperties` | `temperatureDifferenceFloor` | 10 K | 10 |
| `twoTemperatureProperties` | `maxGasHeatingRate` | −1 (off) | not set |
| `twoTemperatureProperties` | `metalFractionCutoff` | floor | 1e-6 (used only with gas laser heating) |
| `fvSolution.solvers` | `T`, `TFinal` | — | — |

## Findings from this reading

These are from the code and the case inputs; no run was made.

1. **The coefficient floor overrides the cut-offs of the exchange model.**
   - `gasMetalExchangeCoeffField()` sets h = 0 where T_l ≥ `gasMetalCutoffTemperature` (3560 K) or α < `minMetalFractionForExchange` (0.5).
   - Step 4 then raises every zero to h_min = 1e6 W/(m³ K), and step 7 keeps it in every interface-mask cell. The interface mask covers α from 1e-9 to 1 wherever ∇α ≠ 0.
   - So exchange continues, at 1e6 W/(m³ K), above the cut-off temperature and in cells with α < 0.5.
   - It also acts in cells with 1e-9 ≤ α < 1e-6, where the lattice equation applies no sink (its mask needs α > 1e-6). There the gas gains heat that no metal loses.
   - Size, from the formula: at T_l − T = 8000 K, q = 8e9 W/m³. That is about 10 mK of gas heating per ns at C_vol ≈ 830 J/(m³ K), negligible against the laser (~1e23 W/m³) and the latent heat.
   - The statements "acts only in interface cells with 0.5 ≤ α < 1 and T_l below the cut-off" in [09](09_gas_metal_exchange.md) and in [CODE_REVIEW.md §2](../CODE_REVIEW.md) are therefore not exact.
2. **The upper cap, not the Kapitza physics, sets the coefficient.**
   - With the case inputs (Z_metal 2.3e7, Z_gas 403, ρ 4506 and 1.1614, so c_eff = 2726 m/s and τ = 7.0e-5), the code's formula gives:
     - h = 2.6e6 W/(m² K) at 300 K, 9.6e7 at 1000 K, 2.6e9 at 3000 K;
     - h_v = h/δ = 1e14 to 2e18 W/(m³ K) for δ = 2–20 nm.
     (Computed by hand from `:2078–2153`; not a solver output.)
   - This is 5 to 9 orders of magnitude above h_max = 5e8. Wherever the Kapitza branch is active, h_v = 5e8 W/(m³ K), before the Courant limiter and the relaxation.
   - The result does not depend on Z, c_eff or T_l³; it is the user cap.
   - The gas–metal exchange is small because of that cap. A surface conductance of 5e8 W/(m³ K) × δ is a few W/(m² K) at δ ≈ 5 nm. The small τ is not the reason.
   - [UNCERTAIN] Whether a phonon (acoustic-mismatch) formula applies to a solid–**gas** interface at all; a gas-kinetic (accommodation) limit is the usual model there. Not checked against literature in this session.
3. **`femtosecondShot` disables only half of the flux cap.** It skips the coefficient cap (step 9) but not the surface-flux clamp in step 18.3, which tests only q_cap > 0. Not set in any case.
4. **The rate limiter of step 18.1 uses the projected T.** In metal-dominated cells, T has already been set to T_l (step 16), while the flux was computed with the gas temperature T_s. The limiter's "headroom" T_max − T is therefore the lattice's, not the gas's. This is inactive at T_max = 50,000 K.
5. **Only the negative part of the continuity residual is used** (step 15). The code comment explains the trade-off: the advective form is exact only where the residual is negative. The gas temperature does not act back on the flow (incompressible gas), so this does not reach the momentum equation.

## Tests

[VERIFICATION.md §1](../VERIFICATION.md) lists the gas–metal exchange as **not covered by a test**. No test isolates `TEqn.H`. The 1-D column test ([02](02_two_temperature.md)) runs through it with the same exchange settings.
