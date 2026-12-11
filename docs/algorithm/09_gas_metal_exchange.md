# 9. Gas–metal heat exchange

Source at commit `4fbae97`. Files:
- `src/twoTemperatureModel.C`, `gasMetalExchangeCoeffField()` (`:2042–2186`): the exchange coefficient;
- `src/TEqn.H`: the gas temperature equation and the flux `gasMetalHeatFlux` (`:356–520`, `:898–1082`).

Inputs: `twoTemperatureProperties.gasMetalExchangeCoeff` and the entries next to it in `system/controlDict`.

## What it computes

The heat q_gas [W/m³ of cell] that hot metal gives to the gas in interface cells:
- the lattice equation removes it ([02_two_temperature.md](02_two_temperature.md));
- the gas temperature equation adds it.

q_gas = h_v (T_l − T)

h_v is a volumetric exchange coefficient [W/(m³ K)], and T is the gas temperature. The case uses the acoustic-mismatch (Kapitza) form:

h = (π²/30) (k_B⁴/(ħ³ c_eff²)) τ T_l³ [W/(m² K)],  τ = 4 z/(1 + z)², z = Z_gas/Z_metal

h_v = h/δ,  δ = V/A_interface

- Z_metal = 2.3e7 Pa·s/m (titanium) and Z_gas = 403 Pa·s/m (air), so τ ≈ 7e-5.
- c_eff is a sound speed: given directly, or the mean of the Debye velocities from the longitudinal and transverse speeds of each phase.
- A_interface = |∇α|V, or V^(2/3) when the gradient is 0.

## Algorithm

1. **Model choice** (constructor, `twoTemperatureModel.C:279–400`), from `gasMetalExchangeCoeff`: a constant, a `Function1` of T_l, or `type kapitza`.
2. **Coefficient field** (`gasMetalExchangeCoeffField()`):
   1. **Kapitza:** the prefactor (π²/30)k_B⁴/(ħ³c_eff²) and the transmission τ (`:2071–2082`).
   2. **For each cell** (`:2088–2151`):
      - zero unless it is an interface cell, |∇α| V^(1/3) > 0, with both metal and gas above `metalFractionFloor`;
      - T = T_l, optionally capped at `maxTemperature`;
      - h = prefactor · τ · T³, and h_v = h/δ.
   3. **For every model** (`:2153–2186`): zero where T_l ≥ `gasMetalCutoffTemperature` (3,560 K in the case) or α < `minMetalFractionForExchange` (0.5).
3. **In `TEqn.H`:**
   - **Bounds:** h_v ∈ [`minGasMetalExchangeCoeff`, `maxGasMetalExchangeCoeff`] (1e6 to 5e8 W/(m³ K)), applied only in interface cells (`interfaceMask`, `:356–360`).
   - **Surface flux cap:** the flux per area is limited to `maxGasMetalHeatFlux` (5e8 W/m²), converted to a volumetric bound with the real temperature difference, not a 1 K reference (`:403–420`).
   - **Gas temperature:** solved implicitly with the exchange term. `gasMetalHeatFlux` is set from the solved temperatures.
   - **Feedback of the cuts:** any cut by the flux limiters is fed back into the gas temperature, so the gas never gains more than the lattice loses (`:1043–1082`).

## Notes

- **Effect is small, but because of the cap, not because of τ.**
  - With the case inputs, the Kapitza formula gives h_v = 1e14 to 2e18 W/(m³ K), far above `maxGasMetalExchangeCoeff` 5e8. So the coefficient is the cap wherever the model is active.
  - The exchange is negligible against the laser and phase-change terms. It mainly keeps the gas temperature from staying at ambient next to hot metal.
  - See [02a_TEqn.md](02a_TEqn.md), finding 2.
- **The cut-offs are not exact.** The floor `minGasMetalExchangeCoeff` 1e6 is applied after the cut-offs. Exchange therefore continues at 1e6 W/(m³ K) above 3560 K and in interface cells with α < 0.5 ([02a_TEqn.md](02a_TEqn.md), finding 1). The amount is negligible.
- **The gas temperature does not act back on the flow,** because the gas is incompressible.
- **Coverage gap:** [VERIFICATION.md §1](../VERIFICATION.md) lists the gas–metal exchange as **not covered by a test**. [CODE_REVIEW.md §2](../CODE_REVIEW.md) notes that it acts only in interface cells with 0.5 ≤ α < 1 and T_l below the cut-off. That holds for the Kapitza coefficient itself, not for the final coefficient (see the note above).
