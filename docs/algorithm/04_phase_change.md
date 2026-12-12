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
   2. **Activation window** (`:1203–1243`). Only inside the given windows (`tStart`/`tEnd`): 5e-8 s in the 2-D cases, 2e-10 s in the 1-D columns. It also stops for good once t > `laserEndTime` + 10 × `evapRelaxationTime` (= `laserEndTime` + 10 ps); this is why the 2-D cases set `laserEndTime` 5e-8 s.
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
      - **Latent heat per volume** q = j_net L a [W/m³], optionally capped by `maxSource`, with j_net adjusted to match. The cases set `maxSource` 1e25, far above the largest q (about 1e20 W/m³ at the 10,000 K limit on 5.5 nm cells), so the cap never acts.
      - **Outputs:**
        - `phaseChangeSource` = −q/C_l [K/s], used by the lattice ([02_two_temperature.md](02_two_temperature.md));
        - `phaseChangeMassFlux` = j_net, used by the recoil ([05_recoil.md](05_recoil.md));
        - `phaseChangeVolumetricRate` = j_net a/ρ₁ [1/s], used by α.
3. **`computeMassTransfer()`** (`:1621–1789`): the volume rate dgdt [1/s] for α.
   - All four cases set `massTransferCoeffs` (`rateMax` 1e11, same window as the phase change). Then dgdt = −C_l · `phaseChangeSource`/(L ρ₁(p, T)) = j_net a/ρ₁, clipped to ±`rateMax` (never reached: at most about 3e9 1/s), and 0 outside the window.
   - Without that dictionary dgdt falls back to `phaseChangeVolumetricRate`, so the metal α loses equals the latent heat removed. Leaving it at zero broke mass and energy conservation whenever the dictionary was missing (`:1660–1680`).
4. **`addExplosiveBoiling()`** (`:1552–1619`), only with explosive boiling on. Add the conversion's volume rate and latent-heat sink, after the mass-transfer step so its latent heat is not turned back into mass ([08_explosive_boiling.md](08_explosive_boiling.md)).

## Notes

- **Evaporation is a surface process here.** It acts only in the cell layer at the α = 0.5 crossing, through a. Bulk superheating is not converted to vapour unless explosive boiling is on.
- **The temperature limit acts in three places with one value:** p_sat, the √T of Hertz–Knudsen, and the recoil temperature (`advancedInterfaceCapturing.C:722` uses `closureTemperatureLimit()`).
  - The 1-D sensitivity sweep showed the launch speed at 332 mJ/cm² depends strongly on this limit: +43 % for 15,000 K instead of 10,000 K.
  - With `criticalEndpoint` it depends on the unsourced p_c: 269–562 m/s for p_c = 0.36–1.44 GPa ([VALIDATION.md §5.2](../VALIDATION.md)).
- **Tests:**
  - Hertz–Knudsen flux in every evaporating cell equals the formula (ratio 1.000000, [VERIFICATION.md §2.2](../VERIFICATION.md));
  - the written saturation pressure equals the Python reference within 1.5e-7 relative for three p_c (`tools/benchmarks/check_psat_field.py`);
  - with the default model the results are byte-identical to before the option existed.

---

# Part 2: implementation in full

Source read at the current branch head. Constants: `SMALL` = 1e-15, `VSMALL` = 1e-300, `GREAT` = 1e15.

## 2.1 Functions and callers

| Function | Lines | Called from | Does |
|---|---|---|---|
| constructor | 45–969 | `createFields.H` | reads and checks every input (§2.2), builds the two phase thermos, calls `correct()` once |
| `correctThermo()` | 974–980 | `TEqn.H` | h_i = h_i(p, T) for both phases, then each thermo's `correct()` |
| `correct()` | 981–1043 | PIMPLE loop, `alphaEqn.H` (after every α update) | §2.3 |
| `setQLaser` | 1045–1049 | time loop | stores the laser field `Q_laser` (written to disk) |
| `updateTwoTemperatureCache()` | 1050–1082 | constructor, `read()` | C_l from `twoTemperatureProperties.Cl`; 2.5e6 with a one-time warning if that dictionary is missing |
| `setClTTM` | 1083–1086 | `createFields.H:701`, `compInterFoam.C:1684, 1741, 1788` | C_l from the two-temperature model (overrides the cache) |
| `latentHeat`, `gasConstant`, `phaseChangeAlphaMin`, `evaporationCoeff` | 1095–1116 | recoil, pocket, explosive boiling | accessors |
| `criticalTemperature`, `criticalPressure` | 1117–1138 | explosive boiling, pocket | fatal error if `Tcritical`/`pcritical` were not given |
| `closureTemperatureLimit` (header :210) | — | this file, `advancedInterfaceCapturing.C:722` | T_c with `criticalEndpoint`, else `maxPhysicalTemperature` |
| `sigma()` | 1140–1163 | surface tension | builds the `surfaceTensionModel` on first use after each `correct()` (which resets it); fatal error on wrong dimensions |
| `computePhaseChange()` | 1165–1550 | `correct()` | §2.4 |
| `addExplosiveBoiling()` | 1552–1619 | `correct()` | §2.6 |
| `computeMassTransfer()` | 1621–1789 | `correct()` | §2.5 |
| `he`, `THE`, `Cp`, `Cv`, `Cpv`, `CpByCpv`, `gamma`, `W`, `rhoEoS`, `nu`, `kappa`, `alphahe`, `kappaEff`, `alphaEff`, `hc` | 1794–2373 | energy equation, transport model | §2.7 |
| `read()` | 2376–2384 | OpenFOAM on file change | `psiThermo::read()`, then the C_l cache and `interfaceProperties::read()` |

## 2.2 All inputs

`phaseChangeCoeffs` is a sub-dictionary of `system/controlDict`; it is **required** (fatal error if missing, `:166–182`). Most scalar keys may also be given at the top level of `controlDict` (`lookupOptionalScalar`, `:229–296`).

| Key | Read at | Default | Cases | Check |
|---|---|---|---|---|
| `latentHeat` (legacy `hf`) | `:335` | required | `hf` 9.1e6 J/kg | > `SMALL`, else fatal |
| `T_melt` (legacy `Tsol`) | `:336` | required | `Tsol` 1941 K | > 0 |
| `T_vapor` (legacy `Tvap`; aliases `Tvapor`, `T_vapor`, `Tvap`) | `:337` | required | `Tvap` 3560 K | > 0 and > `T_melt` |
| `p_ref` | `:433–457` | 101325 Pa with a warning | 101325 | pressure dimensions, finite, > `SMALL` |
| `gasConstant` | `:587–610` | required | 174 J/(kg K) | dimensions J/(kg K), > `SMALL` |
| `saturationModel` | `:621–640` | `clausiusClapeyron` | not set | `criticalEndpoint` or `clausiusClapeyron`, else fatal |
| `Tcritical`, `pcritical` | `:653–676` | 0 (unset) | not set | T_c > `T_vapor`, p_c > 0; both required with `criticalEndpoint` |
| `writeSaturationPressure` | `:691–695` | false | not set | — |
| `evaporationCoeff` (or `stickingCoeff`, with a warning) | `:743–756` | 0.18 with a warning if neither | 0.18 | dimensionless, > `SMALL` (no upper bound) |
| `evapRelaxationTime` | `:758–774` | 1e-12 s | not set | > `SMALL`; only use: the 10 × grace after `laserEndTime` |
| `dtFloor` | `:776–785` | — | not set | warning: has no effect |
| `alphaMin` | `:786–804` | 0.01 | not set | 0 ≤ value < 1 |
| `alphaMax` | `:806–822` | 1.0 | not set | 0 < value ≤ 1; `alphaMin` < `alphaMax` |
| `interfaceGradientCutoff` | `:834–846` | 1e-3 | not set | ≥ 0, finite |
| `maxSource` (else `minCoefficient`, else `transportProperties.phaseChangeMaxSourceDefault`, else 1e7) | `:458–519` | see left | `maxSource` 1e25 W/m³ | power/volume dimensions, finite |
| `onlyAboveVapor` | `:521–525` | false | false | — |
| `tStart`, `tEnd` (lists) | `:527–585` | no window (always on) | (0), (5e-8) in 2-D; (0), (2e-10) in 1-D | same length, finite, tEnd > tStart, ordered, non-overlapping |
| `advancedInterfaceCapturing.maxPhysicalTemperature` | `:372–401` | `GREAT` (no limit) | 10000 K | finite |
| `laserEndTime` (top of `controlDict`) | `:1203` (every call) | `GREAT` | 5e-8 (2-D), 2e-10 (1-D) | — |
| `enhancedLIFTPhysics.phaseExplosionCoeffs.explosionMultiplier` | `:1438–1442` (every call) | 100 | not set | used only if `explosionIndicator` > 0.01 |
| `twoTemperatureProperties.Cl` | `:1058` | 2.5e6 if the dictionary is missing | 2.5e6 J/(m³ K) | — |
| `writePhaseTemperatures` | `:851–860` | false | — | only in debug builds |
| `transportProperties.<phase>.nu`, `.rho` (or top-level `nu1`, `nu2`, `rho1`, `rho2`) | `:890–951` | required | metal 5.2e-7 m²/s, 4506 kg/m³; air 1.55e-5, 1.1614 | finite and > 0 |
| `massTransferCoeffs.rateMax`, `.tStart`, `.tEnd` (in `controlDict`, else `transportProperties`) | `:1645–1690` (every call) | no clip; no window | 1e11 1/s; same windows as above | — |

Keys present in the cases' `phaseChangeCoeffs` that this file **does not read**:
- `model clausius_clapeyron` — the code reads `saturationModel`; the default gives the same model, so harmless;
- `minCoefficient` — ignored because `maxSource` is set (as the case comment says);
- `phaseChangeVolumeSource` — read only by `explosiveBoiling.C:151` and `pEqn.H`;
- `metalFractionCutoff` — read only by the diagnostics tracker (`compInterFoam.C:319`).

## 2.3 `correct()` step by step (`:981–1043`)

1. Reset the surface-tension model (rebuilt on the next `sigma()` call).
2. ψ = α₁ ψ₁ + α₂ ψ₂; μ = α₁ μ₁ + α₂ μ₂; thermal diffusivity α_h = α₁ α_h1 + α₂ α_h2 (volume weights, as in stock OpenFOAM).
3. `interfaceProperties::correct()`: n̂_f and the curvature κ.
4. `computePhaseChange()` (§2.4), then boundary updates of the source and mass-flux fields.
5. dgdt = `computeMassTransfer()` (§2.5).
6. `addExplosiveBoiling()` (§2.6); boundary update of dgdt.
7. Debug builds only: for the first five cells, check that T(h(p, T)) returns T within 1e-6 K; fatal error otherwise.

## 2.4 `computePhaseChange()` step by step

1. Zero `phaseChangeSource`, `phaseChangeMassFlux` and `phaseChangeVolumetricRate`, including boundary values (`:1167–1171`).
2. Create on first call, then zero, the registered field `phaseChangeSaturationPressure` (written only with `writeSaturationPressure`) (`:1178–1200`).
3. **Time gates** (`:1201–1243`):
   - inside one of the activation windows, else return (a one-time "inactive" message);
   - t ≤ `laserEndTime` + 10 × `evapRelaxationTime`, else return.
4. T_l must exist in the registry, else return (`:1245–1252`). An optional `pMetalVapor` field is looked up; none exists in the code or the cases, so p_v,∞ = 0.
5. **Interface area density a** (`:1290–1370`):
   - an unlimited Gauss-linear ∇α (`interfaceAreaGrad`), interpolated to faces;
   - each internal face with α on different sides of 0.5 (half-open test) adds its area, projected on the normal: |S_f · ∇α_f|/|∇α_f| (or |S_f| if |∇α_f| ≤ `VSMALL`);
   - the area goes to the higher-α cell if that cell passes the α window, or if the lower one fails it; otherwise to the lower-α cell;
   - coupled patches: the same rule, counted once on the side that passes the window;
   - a = (sum of areas)/V.
6. T_max = `closureTemperatureLimit()` (`:1375`); the saturation-T lower bound is T_melt.
7. **p_sat(T)** (lambda, `:1381–1428`): T_eval = max(T, T_melt), then min(·, T_max) if T_max is finite. A one-time warning when clamped. `p_sat_endpoint` or `p_sat_cc` (§2.8), then max(p_sat, 0).
8. **Per cell** (`:1443–1550`):
   - T_eff = min(max(T_l, 0), T_max);
   - skip if T_l + `SMALL` < T_melt; if α < `alphaMin` or (α > `alphaMax`, when `alphaMax` < 1); if `onlyAboveVapor` and T_eff < T_vapor; if V ≤ `VSMALL` or α ≤ `VSMALL`; if a · V^(1/3) < `interfaceGradientCutoff`;
   - p_sat = p_sat(T_eff); store it in the published field (with a one-time warning when clamped);
   - j_evap = β p_sat/√(2π R_s max(T_eff, 1)); j_cond = β p_v,∞/√(…) = 0; j = j_evap − j_cond;
   - if `explosionIndicator` exists and > 0.01: j *= 1 + (m − 1) · indicator. The field exists (`enhancedLIFTPhysics`), but it stays 0 because `enablePhaseExplosion false` in all cases;
   - skip if C_l ≤ `SMALL`;
   - q = j L a; if |q| > `maxSource`: q = sign(q) · `maxSource`, j = q/(L a);
   - `phaseChangeSource` = −q/C_l [K/s]; `phaseChangeMassFlux` = j; `phaseChangeVolumetricRate` = j a/ρ₁ (ρ₁ from `transportProperties`).

## 2.5 `computeMassTransfer()` step by step

1. dgdt = 0 (`:1623–1640`).
2. Find `massTransferCoeffs` in `controlDict`, else in `transportProperties`. If neither: dgdt = `phaseChangeVolumetricRate` and return (`:1658–1677`).
3. With the dictionary (all cases): `rateMax` (default −1: no clip), C_l, L, windows; one-time log.
4. C_l ≤ `SMALL`: warning (the loop below still runs, giving 0).
5. Outside every window: return dgdt = 0.
6. Per cell: if |`phaseChangeSource`| ≤ `SMALL`: 0. Else ρ_cell = max(ρ₁(p, T) of the metal thermo, `SMALL`) (falling back to the `transportProperties` ρ₁, or the maximum over cells, if ≤ `SMALL`); dgdt = −C_l · source/(L ρ_cell) = j a ρ₁,tp/ρ_cell · (1/ρ₁,tp) = j a/ρ_cell; clip to ±`rateMax`.

So with the case settings dgdt equals `phaseChangeVolumetricRate` except that it divides by the local equation-of-state density instead of the constant 4506 kg/m³.

## 2.6 `addExplosiveBoiling()` step by step

1. If no `explosiveBoilingMassSource` field is registered: clear the rate, latent power 0, inactive, return.
2. T_l must exist (fatal error otherwise). ρ_metal from the metal thermo; T_c = `criticalTemperature()` (fatal if not given, so explosive boiling needs `Tcritical`).
3. Per cell with S > 0 (S in kg/(m³ s)): r = S/max(ρ_metal, `SMALL`); `explosiveRate` = r; `phaseChangeVolumetricRate` += r; dgdt += r. If 0 < α and C_l > `SMALL`: q = L_Watson(T_l) · S; `phaseChangeSource` −= q/(C_l α), so the lattice (which multiplies by α) loses exactly q; latent power += q V.
4. Boundary update; total latent power reduced over processors.

## 2.7 Mixture thermodynamic functions

- **Enthalpy h** (`:1887–1973`): mass-weighted, h = (α₁ρ₁h₁ + α₂ρ₂h₂)/(α₁ρ₁ + α₂ρ₂ + `SMALL`). The field version uses the stored phase densities; the cell-list version uses ρ_i(p, T) from each equation of state. (Stock OpenFOAM uses volume weights α₁h₁ + α₂h₂ [UNCERTAIN: from memory of the v2406 source].)
- **T from h** (`THE`, `:2059–2171`): Newton iteration T ← T − (h_mix(T) − h)/c_p,mix(T), at most 50 iterations, stop when max |ΔT| < 1e-6 K. Warning if not converged or if the start T ≤ `SMALL`. The derivative ignores dρ_i/dT in the mass weights, so the iteration is a quasi-Newton one; convergence is still checked on |ΔT|.
- **c_p, c_v, c_pv**: mass-weighted. γ = c_p/c_v and c_p/c_pv of the mixture values (not weighted themselves). W from 1/W = Σ Y_i/W_i.
- **ν** = μ/(α₁ρ₁ + α₂ρ₂). **κ**, **α_he**, **κ_eff**, **α_eff**, **h_c**: volume-weighted.

## 2.8 `nearCriticalClosure.H`

C++ copy of `tools/closures/near_critical.py` (tested by `tests/test_near_critical.py`):
- `p_sat_cc` = p_b exp[(L/R_s)(1/T_b − 1/T)];
- `p_sat_endpoint` = p_c for T ≥ T_c, else p_b exp[ln(p_c/p_b)(1/T_b − 1/T)/(1/T_b − 1/T_c)];
- `latent_heat_watson` = L_b ((T_c − T)/(T_c − T_b))^0.38, 0 for T ≥ T_c (greater than L_b below T_b);
- `vdw_constants`: a = 27 R_s² T_c²/(64 p_c), b = R_s T_c/(8 p_c);
- `vdw_pressure` = ρ R_s T/(1 − bρ) − aρ².

No defaults for material constants; only the Watson exponent 0.38.

## 2.9 Magnitudes with the case inputs

Computed from the code formulas (β = 0.18, L = 9.1e6 J/kg, R_s = 174 J/(kg K), T_b = 3560 K, p_b = 101325 Pa, ρ₁ = 4506 kg/m³, a = 1/Δz for a sharp step):

| T_l [K] | p_sat [Pa] | j [kg/(m² s)] | q at Δz = 5.5 nm [W/m³] | dgdt at Δz = 5.5 nm [1/s] |
|---|---|---|---|---|
| 3560 | 1.01e5 | 9.2 | 1.5e16 | 3.7e5 |
| 5000 | 7.0e6 | 5.4e2 | 8.9e17 | 2.2e7 |
| 7000 | 1.4e8 | 9.0e3 | 1.5e19 | 3.6e8 |
| 10000 (limit) | 1.3e9 | 7.1e4 | 1.2e20 | 2.9e9 |

Example row, T = 10,000 K: p_sat = 101325 · exp[(9.1e6/174)(1/3560 − 1/10000)] = 101325 · exp(9.46) = 1.30e9 Pa; j = 0.18 · 1.30e9/√(2π · 174 · 10000) = 2.34e8/3306 = 7.09e4; q = 7.09e4 · 9.1e6/5.5e-9 = 1.17e20; dgdt = 7.09e4/(5.5e-9 · 4506) = 2.86e9.

So `maxSource` 1e25 and `rateMax` 1e11 never act.

## 2.10 Findings

1. **The Hertz–Knudsen latent heat taken from the lattice is α times too small in a partly filled interface cell.** `computePhaseChange` stores −q/C_l (`:1541`). The lattice equation multiplies it by α_phys C_l (`twoTemperatureModel.C:849`), so the lattice loses α q per unit cell volume. The metal removed from α is j a per unit volume (dgdt is not α-weighted), which needs q = j a L. So the energy taken is short by (1 − α) q in that cell. The explosive-boiling sink divides by α for exactly this reason (`:1600–1613`), and the gas-exchange sink was fixed the same way (comment at `twoTemperatureModel.C:850–853`), but the evaporation sink was not.
   - The area goes to the cell with α ≥ 0.5 when it passes the α window (step 5 of §2.4), so the shortfall is at most half of q, and close to 0 on a sharp interface (α ≈ 1 in that cell).
   - The energy audit in `compInterFoam.C:1890–1893` uses the same α C_l · source, so it does not see this.
   - Effect on results: not measured [UNCERTAIN]. q is about 1e20 W/m³ at the 10,000 K limit, against a laser source of up to 7e24 W/m³ (`maxVolumetricSource`), so the latent sink is small during the pulse; it matters more later, when evaporation is the main surface cooling.
2. **Evaporation and recoil end at `laserEndTime` + 10 ps.** The gate at `:1240` returns before anything is computed. The 2-D cases set `laserEndTime` 5e-8 s (beyond the run end) to avoid this, as their comment says; the 1-D cases end it at 0.21 ns, which is beyond their run ends (20 ps and 0.1 ns).
3. **`maxSource` and `rateMax` never act** with the case inputs (§2.9). Harmless.
4. **`model clausius_clapeyron` is not read** (the key is `saturationModel`). Same result by default; misleading if someone edits it.
5. **Two density values for the same conversion.** `phaseChangeVolumetricRate` divides by the constant ρ₁ = 4506; dgdt (used for α in all cases) divides by the local equation-of-state density. In a hot, expanded cell the two differ by the expansion. Effect not measured; the α side (dgdt) is the one that removes metal.
6. **`mixture.correct()` runs up to 8 times per outer iteration** ([03 Part 2 §2.1](03_interface_transport.md)). Every call recomputes all of §2.3–2.6 from the current fields; none of these functions accumulates a counter across calls (`explosiveLatentPower_` is overwritten, not summed). So repeated calls cost time but do not double-count here. (This closes the question left open in 03 finding 9 for this file; `explosiveBoiling.C` is checked in [08](08_explosive_boiling.md).)

## 2.11 Confidence check

| Claim | Confidence | Why |
|---|---|---|
| §2.2–2.8 match the code | High | read line by line; defaults and checks quoted from the source |
| Finding 1 (α-weighted latent heat) | High for the code fact; Low for its size | `:1541` and `twoTemperatureModel.C:849` read directly; no run possible here |
| The §2.9 numbers | High | computed with Python from the code formulas; the example row is worked by hand above |
| No `pMetalVapor` field exists | High | `grep` over `src`, `cases`, `tools` finds no producer |
| Stock OpenFOAM uses volume-weighted h | Medium | from memory |
| Finding 6 (no double counting in this file) | High | no `+=` on a persistent member across calls; `explosiveRate_` and `explosiveLatentPower_` are reset each call |
