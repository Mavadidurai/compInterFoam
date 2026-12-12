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

---

# Part 2: implementation in full

Source read at the current branch head: `src/twoTemperatureModel.C:2042–2186` (`gasMetalExchangeCoeffField()`). The constructor's parsing of `gasMetalExchangeCoeff` (`:279–410`, including how c_eff is derived) is documented in [02](02_two_temperature.md) §2.7. Everything `TEqn.H` does with the coefficient (bounds, Courant limiter, relaxation, flux cap, feedback of the cuts) is documented line by line in [02a](02a_TEqn.md).

## 2.1 Where it runs

Once per call of `TEqn.H` (`TEqn.H:66–69`, see [02a](02a_TEqn.md) step 2). That is every thermal solve: `nThermalCouplingIter` (1) per outer iteration, plus the latent-heat repeats when explosive boiling is on.

## 2.2 All inputs

| Key | Read in | Code default | Cases |
|---|---|---|---|
| `gasMetalExchangeCoeff` (form) | constructor | **required** | `type kapitza` (all four) |
| `Z_metal` | `:298–301` | 2.3e7 Pa s/m | 2.3e7 |
| `Z_gas` | `:302–306` | **383** Pa s/m | **403** (= 1.1614 × 347). Part 1 quotes the case value; [02](02_two_temperature.md) quotes the code default |
| `cEff` | `:308–312` | 0, so derived | absent, so derived from Z/ρ |
| `rho_metal`, `rho_gas` | `:380–400` | — | 4506 (mesh study) or 4515 (the others); 1.1614 |
| `maxTemperature` | constructor | 0 (no cap) | 0 |
| `metalFractionFloor` | `:2087–2092` (`dict_` = `twoTemperatureProperties`) | 1e-6 | 1e-9 |
| `gasMetalCutoffTemperature` | constructor | 0 (off) | 3560 K |
| `minMetalFractionForExchange` | constructor | 0 (off) | 0.5 |

Hard-coded constants:
- k_B = 1.380649e-23 J/K;
- ħ = 1.055e-34 J s (rounded: 0.04 % above CODATA, so the prefactor is 0.12 % low; negligible);
- the interface threshold is `SMALL` = 1e-15 (dimensionless here) and the area threshold is `SMALL` m².

## 2.3 `gasMetalExchangeCoeffField()` step by step

1. Create a temporary field, not registered, filled with the constant `gasMetalExchangeCoeff_` (`:2044–2061`).
2. **`Function1` form:** coefficient = f(T_l) in every cell (`:2063–2070`). There is no interface mask in this function; `TEqn.H` applies one later.
3. **Kapitza form** (`:2071–2151`):
   1. z = Z_gas/(Z_metal + VSMALL); τ = 4z/(1 + z)².
   2. c = max(c_eff, SMALL); prefactor P = (π²/30) k_B⁴/(ħ³ c²).
   3. ∇α by `fvc::grad(metalFraction_)`. The floor f = max(`metalFractionFloor`, VSMALL).
   4. Per cell, with V the cell volume, ℓ = V^(1/3), a = clip(α, 0, 1), g = clip(1 − α, 0, 1):
      - if |∇α| ℓ < SMALL, the coefficient is 0 (not an interface cell);
      - if g ≤ f or a ≤ f, the coefficient is 0;
      - T = max(T_l, 0), capped at `maxTemperature` if that is > 0;
      - A = |∇α| V; if A ≤ SMALL, A = max(V^(2/3), SMALL);
      - δ = max(V/A, SMALL), i.e. δ = 1/|∇α| normally;
      - h = max(P τ T³, 0); coefficient = h/δ = h |∇α|.
4. **All forms** (`:2153–2183`): the coefficient is set to 0 where T_l ≥ `gasMetalCutoffTemperature` (if > SMALL) or α < `minMetalFractionForExchange` (if > SMALL).
5. Correct the boundary conditions and return.

## 2.4 Magnitudes with the case inputs

First, the inputs to the formula:

c_eff = ½ (Z_metal/ρ_metal + Z_gas/ρ_gas) = ½ (2.3e7/4515 + 403/1.1614) = ½ (5094 + 347) = 2721 m/s

z = 403/2.3e7 = 1.752e-5

τ = 4z/(1 + z)² = 7.01e-5

P = (π²/30) k_B⁴/(ħ³ c²) = 1375 W/(m² K⁴)

Then h = P τ T³ per temperature, and the volumetric coefficient at two interface widths:

| T_l [K] | h = P τ T³ [W/(m² K)] | h_v at \|∇α\| = 1/(6 nm) [W/(m³ K)] | h_v at \|∇α\| = 1/(71.4 nm) |
|---|---|---|---|
| 300 | 2.6e6 | 4.3e14 | 3.7e13 |
| 1941 | 7.1e8 | 1.2e17 | 9.9e15 |
| 3560 | 4.4e9 | 7.3e17 | 6.1e16 |

All of these are 5 to 9 orders of magnitude above `maxGasMetalExchangeCoeff` = 5e8 W/(m³ K). So wherever the Kapitza branch survives the masks, `TEqn.H` replaces it by the cap ([02a](02a_TEqn.md), finding 2).

## 2.5 Findings

1. **The applied coefficient is a mesh-dependent constant.** After the cap, h_v = 5e8 W/(m³ K) in an interface cell of thickness ≈ δ. That corresponds to a surface conductance

   h_s ≈ h_v δ = 5e8 × 6e-9 = 3 W/(m² K) on the 6 nm cells

   which scales with the cell size. For comparison, the free-molecular (kinetic) limit for air at 1 atm and 300 K is of order 1e5 W/(m² K) [UNCERTAIN: my own order-of-magnitude estimate, ~p c̄/T with full accommodation; not from a source]. The model therefore exchanges orders of magnitude less heat than a gas can carry. The consequences are limited because the gas is incompressible, so its temperature does not act back on the flow (Part 1).
2. **The acoustic-mismatch (phonon) formula is applied to a gas**, which carries no phonons. Its 7e-5 transmission is still far too large to matter, because the cap acts first. So the physics choice has no effect on the results, but the formula should not be cited as the model of the exchange.
3. **The area fallback compares an absolute area with `SMALL` = 1e-15 m².** That is the size of a face in these meshes. For example, a 6 nm × 50 nm cell at r = 1 µm in the 5° wedge has V ≈ 2.6e-23 m³, so the fallback A = V^(2/3) acts when |∇α| < 1e-15/V ≈ 3.8e7 1/m. It then gives h/V^(1/3) ≈ h × 3.4e7 1/m, which is close to the value it replaces. Hidden by the cap; no effect.
4. **The floor overrides the cut-offs** (applied in `TEqn.H` after this function; [02a](02a_TEqn.md), finding 1): 1e6 W/(m³ K) remains above 3560 K and for α < 0.5 in interface cells.
5. **The code default `Z_gas` = 383 differs from the case value 403.** Both are air-like. With 383 instead of 403, τ changes by −5 %. No effect, because of the cap.

## 2.6 Confidence check

| Claim | Confidence | Why |
|---|---|---|
| §2.3 matches the code | High | read line by line |
| Magnitudes in §2.4 | High for the arithmetic | from the code formula and the case inputs (axisymmetric; the mesh study's ρ_metal 4506 changes c_eff by 0.2 %) |
| Cap sets the coefficient | High | 2.6e6 W/(m² K) × \|∇α\| ≥ 3.7e13 ≫ 5e8 at every T_l ≥ 300 K and every resolved interface |
| Effective h_s ≈ 3 W/(m² K) | Medium | assumes the interface cell thickness ≈ 6 nm; holds where the interface sits in the 6 nm cells |
| Kinetic limit ~1e5 W/(m² K) | Low–Medium | my own estimate, not sourced |
