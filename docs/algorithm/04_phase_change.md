# 4. Mixture properties and phase change (evaporation, saturation pressure)

Source at commit `4fbae97`. Files:
- `src/twoPhaseMixtureThermo.C` (2,385 lines) and `src/twoPhaseMixtureThermo.H`;
- `src/nearCriticalClosure.H` (the saturation-pressure formulas);
- reference implementation: `tools/closures/near_critical.py`, tested in `tests/test_near_critical.py`.

Inputs: `phaseChangeCoeffs` and `evaporationCoeff` in `system/controlDict`. Equations: [MODEL.md §5.1](../MODEL.md).

## What it computes

On every call of `mixture.correct()` (several times per PIMPLE iteration, [00_solver_loop.md](00_solver_loop.md)):

1. **Mixture properties** from α: compressibility ψ, viscosity μ, thermal diffusivity, and the interface normal and curvature (`interfaceProperties::correct()`).
2. **Evaporation at the metal surface,** the Hertz–Knudsen net mass flux per unit interface area:

   j = β [p_sat(T) − p_v,∞] / √(2π R_s T)   [kg/(m² s)]

   - β = 0.18 (`evaporationCoeff`), R_s = 174 J/(kg K).
   - p_v,∞ is the back pressure of metal vapour, 0 in the cases (no `pMetalVapor` field).
3. **Saturation pressure:** Clausius–Clapeyron, or the critical-endpoint curve:
   - `clausiusClapeyron` (default): p_sat = p_b exp[(L/R_s)(1/T_b − 1/T)], with L = 9.1 MJ/kg and 1 atm at T_b = 3560 K;
   - `criticalEndpoint`: p_sat = p_b exp[ln(p_c/p_b)(1/T_b − 1/T)/(1/T_b − 1/T_c)] for T < T_c, and p_c above.
4. **Sinks:**
   - the latent heat taken from the lattice;
   - the volume rate dgdt that removes metal from α;
   - the explosive-boiling sinks ([08_explosive_boiling.md](08_explosive_boiling.md)).

## Algorithm

`twoPhaseMixtureThermo::correct()` (`:981–1043`):

1. **Mixture properties:** ψ, μ and α from the two phases, then `interfaceProperties::correct()`, which gives n̂_f and the curvature κ for the surface tension.
2. **`computePhaseChange()`** (`:1165–1550`):
   1. Zero the outputs (`:1167–1171`). Create or zero the published field `phaseChangeSaturationPressure`, written to disk when `writeSaturationPressure` is on (`:1173–1201`).
   2. **Activation window** (`:1203–1230`). Only inside the given windows (`activationWindows`); the case sets `tEnd` 5e-8 s.
   3. **Interface area density** a = A_cell/V, computed geometrically (`:1271–1296`). A_cell is the sum of |S_f| over the faces where α crosses 0.5, assigned to the metal-side cell. This gives exactly 1/Δz for a sharp step. The older |∇α| with a limited gradient scheme gave about 0 at a sharp step, so evaporation never switched on.
   4. **Temperature limit** T_max = `closureTemperatureLimit()` (`:1297`):
      - T_c with `criticalEndpoint`;
      - otherwise `maxPhysicalTemperature` (10,000 K in the case).
   5. **For each cell** (`:1346–1550`):
      - **Gates:**
        - T_l ≥ T_melt (1941 K);
        - `alphaMin` ≤ α ≤ `alphaMax` (0.01 and 1);
        - optionally T ≥ T_b (`onlyAboveVapor`, off);
        - a resolved interface, a · V^(1/3) ≥ `interfaceGradientCutoff` (1e-3).
      - **T_eff** = min(T_l, T_max).
      - **p_sat(T_eff)** from the formula of the chosen model (`nearCritical::p_sat_cc` or `p_sat_endpoint`); the value is written to the published field.
      - **j_net** = β (p_sat − p_v,∞)/√(2π R_s T_eff). It is multiplied by a phase-explosion factor only when the old phase-explosion model writes `explosionIndicator`; that model is off.
      - **Latent heat per volume** q = j_net L a [W/m³], optionally capped by `maxSource`, with j_net adjusted to match.
      - **Outputs:**
        - `phaseChangeSource` = −q/C_l [K/s], used by the lattice ([02_two_temperature.md](02_two_temperature.md));
        - `phaseChangeMassFlux` = j_net, used by the recoil ([05_recoil.md](05_recoil.md));
        - `phaseChangeVolumetricRate` = j_net a/ρ₁ [1/s], used by α.
3. **`computeMassTransfer()`** (`:1621–1789`): the volume rate dgdt [1/s] for α.
   - If an optional `massTransferCoeffs` rate model is configured, it is used.
   - Otherwise dgdt falls back to `phaseChangeVolumetricRate`, so the metal α loses equals the latent heat removed. Leaving it at zero broke mass and energy conservation whenever the dictionary was missing (`:1660–1680`).
4. **`addExplosiveBoiling()`** (`:1552–1619`), only with explosive boiling on. Add the conversion's volume rate and latent-heat sink, after the mass-transfer step so its latent heat is not turned back into mass ([08_explosive_boiling.md](08_explosive_boiling.md)).

## Notes

- **Evaporation is a surface process here.** It acts only in the cell layer at the α = 0.5 crossing, through a. Bulk superheating is not converted to vapour unless explosive boiling is on.
- **The temperature limit acts in three places with one value:** p_sat, the √T of Hertz–Knudsen, and the recoil temperature (`advancedInterfaceCapturing.C:779` uses `closureTemperatureLimit()`).
  - The 1-D sensitivity sweep showed the launch speed at 332 mJ/cm² depends strongly on this limit: +43 % for 15,000 K instead of 10,000 K.
  - With `criticalEndpoint` it depends on the unsourced p_c: 269–562 m/s for p_c = 0.36–1.44 GPa ([VALIDATION.md §5.2](../VALIDATION.md)).
- **Tests:**
  - Hertz–Knudsen flux in every evaporating cell equals the formula (ratio 1.000000, [VERIFICATION.md §2.2](../VERIFICATION.md));
  - the written saturation pressure equals the Python reference within 1.5e-7 relative for three p_c (`tools/benchmarks/check_psat_field.py`);
  - with the default model the results are byte-identical to before the option existed.
