# 0a. Main program and field set-up, line by line

Source at commit `4fbae97` (`src/` unchanged at the commit of this document). Files:
- `src/compInterFoam.C` (2,090 lines);
- `src/createFields.H` (859 lines);
- `src/postProcess.H` (165 lines).

This document is the detailed companion of [00_solver_loop.md](00_solver_loop.md). It lists every block of the main program in code order. For each block it gives:
- what the block does;
- the dictionary keys it reads, with defaults;
- the checks it makes, and whether they are fatal or only a warning.

Physics that belongs to a model is described in that model's document; here it is only named.

---

## Part A: `compInterFoam.C` before `main()`

### A.1 Includes and global (`:1–80`)

- Stock OpenFOAM headers: `fvCFD`, `pimpleControl`, `fvOptions`, `fvcSmooth`, and others.
- The solver's own headers (`:66–73`):
  - `twoPhaseMixtureThermo.H`
  - `femtosecondLaserModel.H`
  - `twoTemperatureModel.H`
  - `advancedInterfaceCapturing.H`
  - `enhancedLIFTPhysics.H`
  - `explosiveBoiling.H`
- `Foam::Switch verbose(false)` (`:80`) is the one global. It is set from `controlDict.verbose` in `createFields.H:2`. Every model's `if (verbose && master)` log block depends on it. It changes only what is printed, never the solution.

### A.2 Helpers in the anonymous namespace (`:81–149`)

| Helper | Lines | What it does |
|---|---|---|
| `refreshLegacyRecoilPressure(field*)` | `:83–93` | If the pointer is non-null, set the internal field to 0 and correct the boundaries. Used only in the legacy branch, where the advanced interface capturing is off (`:1830–1836`), so the legacy recoil field stays at 0. |
| `compInterFoamCoeffsDict(mesh)` | `:94–104` | Returns `fvSolution.compInterFoamCoeffs` if present, otherwise an empty dictionary. Every key read through it therefore falls back to its default. |
| `recoilFaceValue(p_r)` | `:114–149` | Face value of the recoil pressure, used for the interface traction p_r,f · snGrad(α) · \|S_f\|. See below. |

**`recoilFaceValue` algorithm.** Called by `UEqn.H:150`, `pEqn.H:195` and `pEqn.H:549`.
1. Read `compInterFoamCoeffs.recoilFaceInterpolation`, a word with default `localMax`.
2. If it is `linear`, return `fvc::interpolate(p_r)`. This is the old behaviour, kept so archived runs can be reproduced.
3. If it is anything other than `localMax`, stop with a fatal error.
4. Otherwise compute f_max = `localMax` interpolate(p_r) and f_min = `localMin` interpolate(p_r), and return

   p_r,f = pos0(f_max + f_min) · f_max + neg(f_max + f_min) · f_min.

   For a non-negative p_r this is the larger of the two adjacent cell values.

Why `localMax` is the default (comment `:106–113`): p_r is non-zero only in the surface cell. A linear interpolation therefore halves it on both faces that carry the α jump, so the summed traction is p_r/2 per unit area (measured: 0.5). With `localMax`, Σ_f p_r,f Δα_f = p_r exactly for a monotone interface.

### A.3 `liftProcessTracker(...)`: diagnostics only (`:150–1515`)

This function changes no field; it reads them and prints or writes summaries. It is called once per time step at `:2020`.

**Arguments:** `runTime`, `mesh`, `ttm`, `alpha1`, `rho`, `p_rgh`, `gh`, `mixture`, `U`, `recoilPressurePtr`, `trackerEnabled`, `laser`.

**Gate** (`:166–189`). If `trackerEnabled` is false, print the status once on the master and return. The switch is the `controlDict` key `enableLiftProcessTracker` (default `true`), read at `:1565–1572`.

**Step 1: input parameters, extracted once** (`:190–470`). These are static variables, written into every CSV row so each row carries its case settings.

| Source | Keys (tracker's default if missing) |
|---|---|
| `controlDict` | `maxCo` (0.5), `maxAlphaCo` (0.5), `maxThermalCourant` (0.5), `maxDi` (20), `thermalFluxRelax` (0.15), `adjustTimeStep` (true), `deltaT` (1e-15), `maxDeltaT` (1e-14), `minDeltaT` (5e-16), `endTime` (2e-10), `laserStartTime` (0), `laserEndTime` (2e-10) |
| `phaseChangeCoeffs` | `Tvap`, `Tsol`, `hf`, `gasConstant`, `p_ref`, `maxSource`, `evaporationCoeff` (0), `evapRelaxationTime` (1e-12), `alphaMin` (0.001), `metalFractionCutoff` (1e-6) |
| `twoTemperatureProperties` | `Cl`, `De`, `Ce_coeff`, `maxTe` (20000), `maxTl` (10000), `minTe` (200) |
| `advancedInterfaceCapturing` | `momentumAccommodationCoeff` (0), `stickingCoeff` (0), `recoilMax` (0; if absent, `maxRecoilPressure`) |
| `laserProperties` | pulse energy, pulse width, wavelength, spot size, focus x/y/z, `absorptionCoeff` (0), `reflectivity` (0) |
| `thermophysicalProperties.metal` | `Cp`, `mu`, `molWeight`, `rho0` (0 if absent) |
| mesh | total cells, domain volume, minimum and maximum cell volume |

> **Caution.** These defaults are the tracker's own fallbacks, used only for the CSV.
> - When a key is absent, the model that uses it may apply a different default. Example: the time step uses `maxAlphaCo` defaulting to `maxCo` (`:1638–1639`), but the tracker reports 0.5.
> - So an `input_*` column is the value from the dictionary when the key is present, and only the tracker's guess when it is not.

**Step 2: field summaries** (`:473–492`).
- Temperatures:
  - T_e,max = gMax(T_e);
  - T_l,max, T_l,min, T_l,avg;
  - spread = T_l,max − T_l,min.
- Recoil: p_r max and min (0 if there is no recoil field).
- Laser:
  - peak Q = gMax(Q_laser);
  - metal laser power P_L = ∫ α Q_laser dV.
- Pressure: max, min and average of p = p_rgh + ρ gh.

**Step 3: metal volume and loss** (`:523–591`).
1. V_m = Σ α V_cell · 10¹⁸, in µm³.
2. Initial volume, on the first call only:
   - read `alpha.metal` from the start-time directory and integrate it the same way;
   - if that directory was purged, use the current V_m and print a warning once (`:558–583`).
3. Loss % = max(0, (V_m,0 − V_m)/V_m,0 · 100), computed only if V_m,0 > SMALL.

**Step 4: metal velocity** (`:597–624`). Over cells with α > 0.01:
- max\|U\|;
- the α V-weighted average speed, avgVel;
- the metal mass Σ α ρ V.

**Step 5: vapour plume** (`:627–669`).
- A cell counts as plume if α < 0.01 and (ρ > 10 kg/m³ or the mixture T > 500 K).
- The mixture T is used because T_l is held at ambient in gas cells (`:640–642`).
- Outputs: plume volume, cell count, maximum speed and the ρV-weighted average speed.

**Step 6: interface** (`:672–688`).
- Count the cells with 0.01 < α < 0.99.
- Area ≈ Σ V_cell^(2/3). This is a cell-size proxy, not a reconstructed area.

**Step 7: separation detector** (`:691–747`). Uses static history: previous V_m, avgVel and p_r,max, plus the maximum p_r seen so far.
- Rates:
  - metal loss rate = (V_prev − V)/Δt;
  - acceleration = (avgVel − avgVel_prev)/Δt;
  - recoil drop rate = (p_r,prev − p_r)/Δt.
- Recoil collapse: drop rate > 5 × 10¹¹ Pa/s, or p_r < 0.75 p_r,prev.
- Separation is detected **once** when all of these hold:
  - maxRecoilSeen > 10⁷ Pa;
  - p_r < 0.5 maxRecoilSeen;
  - avgVel > 50 m/s;
  - the recoil has collapsed.

**Step 8: velocity spread and fluctuation energy** (`:750–791`). Over cells with α > 0.01:
- σ_U = √( Σ αV (\|U\| − avgVel)² / Σ αV );
- KE_fluct = Σ ½ ρ α V \|U − Ū_m\|², where Ū_m is the mass-weighted mean velocity vector.

The CSV calls this `fluctuation_KE`. The code comment notes it is not turbulence, because the flow is laminar.

**Step 9: time to ejection** (`:794–809`). Only before separation, and only if p_r,max > 10⁷ Pa and the acceleration a > 10¹⁰ m/s². Then:
- t_ej = (100 − avgVel)/a, by linear extrapolation to 100 m/s;
- otherwise the value is −1.

**Step 10: kinetic efficiency** (`:814–819`).
- E_abs = Σ P_L Δt, a static cumulative sum.
- η = ½ m_metal avgVel² / E_abs · 100 %.

**Step 11: shock flag** (`:822–830`). The flag is set when max\|∇p\| > 10¹⁵ Pa/m.

**Step 12: events** (`:833–857`). Printed once each:
- avgVel > 100 m/s;
- avgVel > 500 m/s;
- first shock.

**Step 13: progress label** (`:887–1079`). There are 17 labels. The thresholds are named constants at `:896–906`. Each condition below raises the candidate label to the number shown:

| # | Label | Condition |
|---|---|---|
| 1 | LASER_ACTIVE | peak Q > 10⁶ W/m³ |
| 2 | ABSORPTION | T_e,max > 500 K |
| 3 | HEATING | T_l,max > 500 K |
| 4 | PRE-MELT | T_l,max > 0.773 T_melt |
| 5 | MELTING | T_l,max > T_melt |
| 6 | VAPORIZING | T_l,max > T_vap |
| 7 | HOT_HIGH_PRESSURE | T_l,max > 5000 K and p_max > 10⁷ Pa |
| 8 | RECOIL | p_r,max > 10⁷ Pa |
| 9 | EJECTION | max\|U\| > 10 m/s |
| 10 | ACCELERATION | max\|U\| > 100 m/s |
| 11 | TRANSFER | loss > 2 % |
| 12 | COOLING | T_l,max < 3000 K and t > 50 ps |
| 13 | CONDENSING | cooling and T_l,max < T_vap |
| 14 | BELOW_MELT | cooling and T_l,max < T_melt |
| 15 | NEAR_AMBIENT | heating seen, T_l once > 500 K, cooling, T_l,max < 500 K |
| 16 | EQUILIBRIUM | near ambient and spread < 200 K |

How the label is applied:
- The label is **monotone**: detected = max(candidate, current).
- Each new label is announced once.
- T_melt and T_vap come from the mixture (`mixture.T_melt()`, `mixture.T_vapor()`).
- The label affects only the log and the CSV `phase` column.
- Progress % = min(label/16 · 100, 100) (`:1113–1128`). During HEATING a fraction (T_l,max − 500)/(1500 − 500), limited to [0, 0.999], is added.

**Step 14: console report** (`:1081–1304`). Printed on the first call and then every 10th call.

It ends with plausibility warnings:
- T_l,max > 15,000 K.
- max\|U\| > `compInterFoamCoeffs.maxReasonableVelocity`. A value ≤ SMALL (including the default 0) means 5000 m/s. This warning also prints the ideal recoil-jet speed √(2 p_r,max/ρ_metal).
- Loss > 50 %.
- Label < 5 at t > 100 ps.

**Step 15: CSV file** (`:1306–1515`).
- File: `<case>/liftProcessTracking.csv`, written by the master, one row per time step.
- It is opened in append mode. The header is written only if the file did not exist, so a restart appends.
- Columns (`:1330–1372`):
  - 32 output columns: `time_ps`, `phase`, `phase_num`, `progress_pct`, temperatures, pressure, recoil, metal volume, loss and loss rate, velocities and their spread, acceleration, interface, vapour, `fluctuation_KE_nJ`, `kinetic_eff_pct`, pressure gradient, shock, separation, time to ejection, `laserPower_W`, `peakQLaser_TWm3`;
  - then the 48 `input_*` columns from Step 1.
- In the CSV the label is spelled `PRE_MELT`; on the console it is `PRE-MELT`.

---

## Part B: `main()`: start-up (`:1518–1588`)

1. **`#include "postProcess.H"`** (`:1518`). With the `-postProcess` option, this runs only the function objects on the existing time directories and returns. For each time it builds `createFields.H` (guarded by `CREATE_FIELDS_DONE`) and executes `controlDict.functions`. A normal run skips it. This is stock OpenFOAM's file with the guard added.
2. **Stock set-up** (`:1520–1524`): `addCheckCaseOptions`, `setRootCaseLists`, `createTime`, `createMesh`, `createTimeControls`. The last reads `adjustTimeStep`, `maxCo` and `maxDeltaT` from `controlDict`.
3. **`createFields.H`** (`:1525–1528`) inside `#ifndef CREATE_FIELDS_DONE`. See Part C.
4. **Explosive boiling** (`:1530–1548`).
   - Take a reference to `mixture.phaseChangeSource()`.
   - Construct `explosiveBoiling explosive(mesh, controlDict)`.
   - **Fatal** if it is enabled while the advanced interface capturing is off: the layer marking needs its glass-side surface test.
5. **Debug-only** references to the ψ fields (`:1550–1557`).
6. **Stock time controls** (`:1559–1561`): `readTimeControls`, `CourantNo`, `setInitialDeltaT`.
7. **`pimpleControl pimple(mesh)`** (`:1563`) reads `fvSolution.PIMPLE`: `nOuterCorrectors`, `nCorrectors`, `nNonOrthogonalCorrectors` and so on.
8. **`enableLiftProcessTracker`** (`:1565–1580`), default `true`. Its status is printed.
9. A comment at `:1582–1585` records that function objects are run by `Time` itself. Earlier explicit `start()`/`execute()` calls ran them two or three times per step.

## Part C: `createFields.H`, in order

| # | Lines | Block | Keys and defaults | Checks |
|---|---|---|---|---|
| C1 | `:1–2` | `verbose` | `controlDict.verbose` (false) | none |
| C2 | `:3–24` | Local time stepping guard | `ddtSchemes` | **Fatal** if `localEuler` (LTS) is selected. The laser timing, phase-change kinetics and electron sub-cycling all use the physical time. |
| C3 | `:26–40` | `p_rgh` | `MUST_READ` | It must be an **absolute** pressure, e.g. 1e5 (see C17). |
| C4 | `:42–56` | `U` | `MUST_READ` | none |
| C5 | `:58–73` | `phi` | `READ_IF_PRESENT`, otherwise `fvc::flux(U)` | A commented-out `recoilTractionf` field follows (`:74–94`); it is unused. |
| C6 | `:99–112` | `T`, the mixture temperature | `READ_IF_PRESENT`, otherwise uniform 300 K | none |
| C7 | `:115–127` | `dgdtComp`, the compressibility dilatation source of the α equation [1/s] | not read, not written; 0 | Set in `pEqn.H` after the pressure solve. |
| C8 | `:129–146` | `gasMetalHeatFlux` [W/m³] | `READ_IF_PRESENT`, written; otherwise 0 | See [09](09_gas_metal_exchange.md). |
| C9 | `:153–166` | `constant/transportProperties` | registered dictionary | none |
| C10 | `:168–195` | Phase names | `transportProperties.phases`; otherwise `metal`, `gas` | none |
| C11 | `:197–286` | Seeding of the phase temperatures `T.<metal>` and `T.<gas>` | none | If a file is missing, write a copy of `T` (with its boundary conditions), then **free** the copy. The phase thermo then reads and owns the field, as on a restart. Before this fix, a fresh start kept a frozen copy. |
| C12 | `:288` | `twoPhaseMixtureThermo mixture(U, phi)` | its own dictionaries; see [04](04_phase_change.md) | This creates `alpha.metal` and `alpha.<gas>` and the two phase thermos. |
| C13 | `:289–325` | σ report | `sigma` (a scalar or a sub-dictionary) | Verbose only: σ min, max and average against the input. |
| C14 | `:327–360` | `alpha1`/`alpha2` references and registry check | none | **Fatal** if the registry holds another object under the same name. The laser and interface models look the α fields up by name and would otherwise read a stale copy. |
| C15 | `:361–374` | Empty-film check | tolerance 1e-6 (hard-coded) | **Warning** if max α < 1e-6. Then `alpha1.oldTime()` and `alpha2.oldTime()` are called so a cold start has old-time data. |
| C16 | `:393–434` | ρ₁, ρ₂, ρ = α₁ρ₁ + α₂ρ₂; flux-required for `p_rgh` and α₁; `g`; `hRef` | `constant/g` (`MUST_READ`); `PIMPLE.hRef` (0 m) | none |
| C17 | `:434–513` | gh, ghf and the absolute pressure p = p_rgh + ρ gh | none | See below. |
| C18 | `:514–528` | Reference cell; `rhoPhi` = interpolate(ρ) φ | `PIMPLE.pRefCell`/`pRefPoint`, `pRefValue` (stock `setRefCell`) | none |
| C19 | `:530–557` | `dgdt` reference (the mixture's mass-transfer rate); `alphaPhi10` | `alphaPhi10` `READ_IF_PRESENT` (restart), otherwise φ · interpolate(α₁) | none |
| C20 | `:558–573` | `compressibleInterPhaseTransportModel transportModel(rho, U, phi, rhoPhi, alphaPhi10, mixture)` | see [11](11_transport_model.md) | Comment: the interface normal comes from `mixture.nHatf()`, updated at every α correction. A frozen copy from the initial α used to be used. |
| C21 | `:576–580` | `K` = ½\|U\|²; `IOMRFZoneList MRF`; `fv::options` | `constant/MRFProperties`, `fvOptions` (optional) | none |
| C22 | `:582–590` | `useAdvancedCapturing` | `controlDict.useAdvancedInterfaceCapturing` (true) | none |
| C23 | `:597–637` | Laser dictionary and timing merge; `femtosecondLaserModel laser(mesh, laserPropertiesDict)` | see below | **Fatal** if `laserEndTime` is set nowhere. |
| C24 | `:642–682` | Two-temperature dictionary merge | see below | **Fatal** if it is in neither place. |
| C25 | `:683–701` | Energy tolerance; `twoTemperatureModel ttm(mesh, dict, alpha1)`; `mixture.setClTTM(ttm.Cl())` | `energyTolerance` (0.1), overridden by `energyTol` if present | Synchronises the lattice C_l cached in the mixture. |
| C26 | `:703–749` | α solver controls | from `fvSolution.solvers."alpha.metal"`: `nAlphaSubCycles` (1), `nAlphaCorr` (2), `nLimiterIter` (3), `MULESCorr` (false), `alphaApplyPrevCorr` (false), `icAlpha` (0), `scAlpha` (0); also `talphaPhi1Corr0`, the cached correction flux | none |
| C27 | `:751–805` | Interface capturing | none | If `useAdvancedCapturing`, construct `advancedInterfaceCapturing(mesh, alpha1, mixture, T, &ttm.Tl())` and point `recoilPressurePtr` at its `recoilPressure()`. Otherwise create a zero `recoilPressure` field (`AUTO_WRITE`) held by the `autoPtr`. |
| C28 | `:806–826` | Optional `enhancedLIFTPhysics` | present only if `controlDict.enhancedLIFTPhysics` exists; receives `laser.wavelength()` | See [10](10_enhanced_lift_physics.md). |
| C29 | `:828–859` | Verbose metal-volume report | none | **Warning** if the metal fraction is ≤ 0.1 % of the domain ("run setFields"). |

**C17 in detail** (`:434–513`):
1. ghRef = g · (−ĝ h_ref) if \|g\| > SMALL, otherwise 0.
2. gh = g · C − ghRef; ghf = g · C_f − ghRef.
3. **p is the thermo's registered pressure** (`p = mixture.p()`), set to p_rgh + ρ gh. Comment `:449–455`: a second field named `p` used to fail to register, so the thermo pressure stayed frozen at its initial value.
4. Positivity check, over cells with α₂ > 1e-6 for the minimum and cells with α₂ > 0.5 for the volume-weighted mean.
   - With no gas cell at all, the mean over the whole domain is used.
   - **Fatal** if either holds:
     - a fresh start (startTime ≤ 0) with mean p ≤ 0 (an uninitialised or gauge `p_rgh`);
     - p_min ≤ 0 in the gas with a compressible gas (max ψ₂ > 0).
   - Otherwise, if p ≤ 0 somewhere, only a **warning**. This is the tension of the incompressible pressure on a restart and has no thermodynamic effect.

**C23 laser timing merge** (`:597–636`):
1. Read `constant/laserProperties`.
2. `laserStartTime`: from `controlDict` if present, otherwise from `laserProperties` (default 0). The value is written back into the laser dictionary.
3. `laserEndTime`: from `controlDict` if present, otherwise from `laserProperties`, otherwise equal to the start time.
4. **Fatal** if neither dictionary has `laserEndTime`.

**C24 two-temperature merge** (`:642–682`):
- Base: `constant/twoTemperatureProperties`, if it exists.
- Then `controlDict.twoTemperatureProperties` is **merged** over it, so `controlDict` wins.
- **Fatal** if neither exists.

---

## Part D: `main()`: the time loop (`:1589–2075`)

Steps 1–5 and 15–16 are summarised in [00_solver_loop.md](00_solver_loop.md); the step-by-step detail with every key is here.

**D1. Mesh update** (`:1592–1607`). `mesh.readUpdate()`.
- If the mesh changed, recompute gh, ghf and p_rgh = p − ρ gh.
- On a topology change, also recompute φ, ρφ and αφ.
- The cases use a fixed mesh, so this does nothing there.

**D2. Time step** (`:1608–1667`).
1. `readTimeControls` (stock) re-reads `adjustTimeStep`, `maxCo` and `maxDeltaT` **every step**. This is why the run driver can change `maxDeltaT` in stages while the run is going.
2. `CourantNo.H` (stock) gives Co.
3. Interface Courant number (`:1620–1637`):

   Co_α = ½ max_cells( I_c Σ_f \|φ_f\| / V_c ) Δt,   with I_c = 1 if 0.01 < α_c < 0.99, else 0.
4. Read `controlDict.maxAlphaCo`, default = `maxCo` (`:1638–1639`).
5. If `adjustTimeStep`:
   - f_max = min( maxCo/(Co + SMALL), maxAlphaCo/(Co_α + SMALL) );
   - f = min( min(f_max, 1 + 0.1 f_max), 1.2 );
   - Δt_new = min( f · Δt_old, maxDeltaT ).

   Growth is therefore at most 20 % per step. A reduction is applied in a single step.

   `minDeltaT` is **not** enforced. Outside the tracker's CSV (Part A.3, Step 1) no file in `src/` reads it (checked with `grep`).
6. `++runTime` (`:1669`).

**D3. Laser** (`:1673–1684`).
- `laser.update()` and `laser.correct()`;
- Q = `laser.source()`;
- `mixture.setQLaser(Q)`;
- `mixture.setClTTM(ttm.Cl())`.

See [01](01_laser.md).

**D4. Explosive boiling marking** (`:1686–1706`).
- Reset the per-step accumulators: `explosiveLatent`, `explosiveMetalAfter`, `explosiveOtherSource`.
- If enabled, call `explosive.update(α₁, T_l, AIC, ρ₁, C_l, L, T_vap, T_c)` on the state at the **start** of the step.

See [08](08_explosive_boiling.md).

**D5. PIMPLE outer loop** (`while (pimple.loop())`, `:1710–1855`):
1. `mixture.correct()`: properties and phase-change sources ahead of the α sub-cycle.
2. `compressibleAlphaEqnSubCycle.H`: the α transport, see [03](03_interface_transport.md).
3. In the final outer iteration with explosive boiling enabled, record the metal mass Σ α₁ ρ₁ V (`:1718–1722`).
4. `transportModel.correctPhasePhi()`, then `mixture.correct()`.
5. **Thermal coupling** (`:1727–1742`). Repeat `controlDict.nThermalCouplingIter` times (default 1; the key is read again every outer iteration):
   - `TEqn.H`;
   - `ttm.solve(Q_laser, phaseChangeSource, gasMetalHeatFlux)`;
   - `mixture.setClTTM`.
6. **Latent-heat iteration** (`:1758–1793`). Only in the final outer iteration, with explosive boiling enabled and a non-empty layer.
   - Loop:
     - L_used = `mixture.explosiveLatentPower()`;
     - `mixture.correct()`;
     - L_now = the same quantity again;
     - change = \|L_now − L_used\| / max(\|L_now\|, \|L_used\|, VSMALL).
   - Stop when change ≤ `explosiveBoiling.latentTolerance` (1e-4) or after `latentCorrectors` (20) repeats.
   - Otherwise repeat `TEqn.H` and `ttm.solve`.
   - The step's latent energy is L_used · Δt.

   Comment `:1794–1799`: the mixture T is **not** overwritten with T_l. `TEqn.H` already projects T → T_l where α > 0.9. Overwriting T everywhere pinned the gas at ambient and removed the plume's expansion.
7. **Enhanced physics** (`:1801–1815`). If present, `liftPhysics->updateAll(T_l, α₁, ρ, U)`.
8. `mixture.correct()`.
9. **Recoil** (`:1819–1836`).
   - With the advanced interface capturing: `calculateRecoilPressure()`, see [05](05_recoil.md) and [06](06_vapour_pocket.md).
   - Otherwise: `refreshLegacyRecoilPressure`, which keeps the field at 0.
10. `UEqn.H`, see [07](07_momentum_pressure.md).
11. Pressure correctors (`while (pimple.correct())`): `calculateRecoilPressure()` **again**, then `pEqn.H`. The recoil is therefore recomputed with the latest pressure and temperature before every pressure solve.
12. If `pimple.turbCorr()`, call `transportModel.correct()`.

**D6. Droplet breakup** (`:1857–1871`), only if enabled:
- `liftPhysics->applyBreakup(α₁, U)`;
- α₂ = 1 − α₁;
- ρ = α₁ρ₁ + α₂ρ₂;
- `mixture.correct()`.

**D7. Energy audit** (`:1872–2018`). This is a diagnostic; it never changes the solution.
- E_k = ∫ ½ ρ \|U\|² dV
- E_e = ∫ α₁ ∫₀^{T_e} C_e dT dV, from `ttm.electronInternalEnergy(T_e)`. The comment notes that C_e T_e would double-count for a linear C_e.
- E_l = ∫ α₁ C_l T_l dV
- E_gas = ∫ α₂ (ρ₂ he₂ − p) dV
- E_tot = E_k + E_e + E_l + E_gas
- Sources of the step: S = ∫ (α₁ Q_laser + α₁ C_l S_pc) dV · Δt
- Boundary flux:
  - B = Σ over patches that are not `wall`, `symmetryPlane`, `empty`, `processor` or `cyclic` of Σ_f interpolate(ρ(½\|U\|² + he₂)) φ_f;
  - the cumulative sum is kept for the message only.
- Check:
  - r = \|E_tot − E_prev + B Δt − S\| / max(\|E_prev\|, \|E_tot\|, `energyCheckMinEnergy` (1e-6));
  - **warning** if \|E_prev\| > `energyCheckMinEnergy` and r > `energyTolerance` (C25, default 0.1);
  - with `energyCheckIncludeBoundaryFlux false` (default true), B is left out.
- `E_prev` is a static initialised **on the first call to the current E_tot**. On the first step the check therefore reduces to \|B Δt − S\|/denom.

**D8. Tracker** (`:2020–2034`). See Part A.3.

**D9. Explosive-boiling report** (`:2042–2057`).
- `explosive.report(latent, pocket gain, α₁, T_l, metalAfter, otherSource)` gives the balance line of the step.
- At a write time, the layer is **marked again** from the final state, so the written `explosiveLayer` matches the written α and T_l.

**D10. Write** (`:2060–2072`). Write the laser, the two-temperature model, and either the interface capturing or the legacy recoil field. The registered fields are written by `runTime.write()` itself.

**D11. End** (`:2077–2089`). `pInterfaceCapturing->clearInternalFields()`; return 0.

---

## Safeguards in this part of the code, collected

| Safeguard | Where | Fatal or warning |
|---|---|---|
| Local time stepping (`localEuler`) rejected | C2 | fatal |
| Duplicate registration of α fields | C14 | fatal |
| Empty film (max α < 1e-6) | C15 | warning |
| Absolute-pressure check (uninitialised or gauge `p_rgh`; p ≤ 0 with a compressible gas) | C17 | fatal |
| Local p ≤ 0 with an incompressible gas | C17 | warning |
| Missing `laserEndTime` | C23 | fatal |
| Missing two-temperature properties | C24 | fatal |
| Explosive boiling without the advanced interface capturing | B4 | fatal |
| Unknown `recoilFaceInterpolation` | A.2 | fatal |
| Energy audit beyond `energyTolerance` | D7 | warning |
| Plausibility of T, \|U\|, loss and progress | A.3 Step 14 | console warning |

## All inputs read by these two files

| Dictionary | Key | Default | Used at |
|---|---|---|---|
| `controlDict` | `verbose` | false | C1 |
| `controlDict` | `useAdvancedInterfaceCapturing` | true | C22 |
| `controlDict` | `laserStartTime` / `laserEndTime` | from `laserProperties`; start 0 | C23 |
| `controlDict` | `twoTemperatureProperties` (sub-dictionary) | `constant/` file | C24 |
| `controlDict` | `enhancedLIFTPhysics` (sub-dictionary) | absent, so off | C28 |
| `controlDict` | `enableLiftProcessTracker` | true | B8 |
| `controlDict` | `maxAlphaCo` | `maxCo` | D2 |
| `controlDict` | `adjustTimeStep`, `maxCo`, `maxDeltaT` | stock | D2 |
| `controlDict` | `nThermalCouplingIter` | 1 | D5.5 |
| `controlDict` | `energyCheckMinEnergy` | 1e-6 | D7 |
| `controlDict` | `energyCheckIncludeBoundaryFlux` | true | D7 |
| `controlDict` | `explosiveBoiling.latentTolerance`, `latentCorrectors` | 1e-4, 20 | D5.6 (read by `explosiveBoiling`) |
| two-temperature dictionary | `energyTolerance` / `energyTol` | 0.1 | C25, D7 |
| `fvSolution.PIMPLE` | `hRef` | 0 | C16 |
| `fvSolution.PIMPLE` | `pRefCell`/`pRefPoint`, `pRefValue` | stock | C18 |
| `fvSolution.solvers."alpha.metal"` | `nAlphaSubCycles`, `nAlphaCorr`, `nLimiterIter`, `MULESCorr`, `alphaApplyPrevCorr`, `icAlpha`, `scAlpha` | 1, 2, 3, false, false, 0, 0 | C26 |
| `fvSolution.compInterFoamCoeffs` | `recoilFaceInterpolation` | `localMax` | A.2 |
| `fvSolution.compInterFoamCoeffs` | `maxReasonableVelocity` | 0, meaning 5000 m/s | A.3 Step 14 |
| `constant/transportProperties` | `phases` | (metal gas) | C10 |
| `constant/g` | `value` | must exist | C16 |

## Tests

- **Restart and append behaviour of the CSV file.** No automated test. It was checked by hand during the restart checks of the near-critical plan [UNCERTAIN: that the CSV append was among the items checked; the restart checks compared fields].
- **Absolute pressure check.** Exercised by every case, which starts with `p_rgh` uniform 1e5.
- **`recoilFaceValue`.** The 0.5 against 1.0 traction factor is recorded in the code comment (`:106–113`) and in [05](05_recoil.md).
