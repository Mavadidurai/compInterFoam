# 2. Two-temperature model (electrons and lattice)

Source at commit `4fbae97`. Files: `src/twoTemperatureModel.C` (2,330 lines), `src/twoTemperatureModel.H`, and `src/TEqn.H`, which assembles the gas temperature and the gas–metal heat flux. Inputs: `twoTemperatureProperties` in `system/controlDict`. Equations: [MODEL.md §4](../MODEL.md).

## What it computes

The electron temperature T_e and the lattice temperature T_l of the metal. Weighted by the metal fraction α, with the metal moving at the velocity of the volume-of-fluid flux:

C_e(T_e) ∂T_e/∂t = ∇·(k_e ∇T_e) − G (T_e − T_l) + Q_laser
C_l ∂T_l/∂t = ∇·(k_l ∇T_l) + G (T_e − T_l) + C_l S_pc − q_gas

- **C_e(T_e):** electron heat capacity.
  - `fsLIFT_332mJ_Ti_meshStudy`: 318 T_e J/(m³ K).
  - `fsLIFT_332mJ_axisymmetric` and the two 1-D columns: 630 T_e (see Part 2, §2.9).
- **G(T_e):** electron–lattice coupling.
  - Mesh study: a table that is flat at 2.5e18 W/(m³ K) from 1000 K.
  - The other cases: a table that rises to 1e20.
- **k_e:** electron conductivity, Drude form k_e0 T_e/T_l, with k_e0 = 18.9 W/(m K). The two 1-D columns give no `ke0` and use C_e D_e instead.
- **k_l:** lattice conductivity, 4.5 W/(m K) up to 1000 K, then 4.5 (1000/T_l)^0.5 (`klHighTThreshold 1000`, `klExponent 0.5` in every case). At 4000 K this is 2.25 W/(m K).
- **C_l:** lattice heat capacity, 2.5e6 J/(m³ K).
- **S_pc:** the phase-change term ([04_phase_change.md](04_phase_change.md)).
- **q_gas:** the heat given to the gas ([09_gas_metal_exchange.md](09_gas_metal_exchange.md)).

## Algorithm

Called as `ttm.solve(QLaser, phaseChangeSource, gasMetalHeatFlux)` once per outer iteration, after `TEqn.H` ([00_solver_loop.md](00_solver_loop.md), step 6.4). Function `twoTemperatureModel::solve` (`:1395–1888`).

1. **Inputs, masks and bounds** (`:1402–1486`).
   - α_eff = clamp(α, `metalFractionFloor` = 1e-6, 1) for the capacities and diffusion; α_phys = clamp(α, 0, 1) for the sources.
   - Active mask = cells with α above `metalFractionCutoff` (`metalActiveMask()`, `:657–694`).
   - Bounds: T_e in [`minTe`, `maxTe`] and T_l in [`minTl`, `maxTl`], applied before the solve (`applyTemperatureBounds()`, `:704–741`).
     - The 2-D cases set 200 K and 50,000 K for both.
     - The 1-D columns set maxTe 18,000 K and maxTl 10,000 K.

2. **Number of electron sub-cycles** (`electronSubCycleCount()`, `:1299–1376`):

   n = max(`electronSubCycles`, ⌈Δt/`maxElectronDeltaT`⌉, `minElectronSubCycles`), optionally ≤ `maxElectronSubCycles`

   The sub-step is Δt_sub = Δt/n. The cases set `maxElectronDeltaT` 1e-15 s.

   **But that limit is never applied.** The code applies it only if the value is `> SMALL` (`:1352`), and `SMALL` is exactly 1e-15 in OpenFOAM v2406. So in every case n = `electronSubCycles` = 4, and Δt_sub = Δt/4. See Part 2, §2.8, finding 1.

3. **Energy bookkeeping before the solve** (`:1530–1560`): laser energy ∫α_phys Q dV Δt, phase-change energy ∫α_phys C_l S_pc dV Δt, and the gas exchange. These feed the energy audit.

4. **Sweeps and sub-cycles** (`:1590–1690`). For `nInnerCouplingSweeps` (default 1; **3** in every case), each sweep starting again from the old-time values. **Both** equations are solved in every sub-cycle:
   1. **Properties** at the current temperatures (`electronPhononCoupling()`, `:1983–2040`; `kl()`):
      - G = G(max(T_e, T_l)), from a `Function1` table or a constant.
   2. **Lattice equation** (`solveLatticeEquation()`, `:802–888`), implicit in T_l, with C_l weighted by α_eff in active cells and C_l alone in inactive ones:

      (cap/Δt_sub) T_l − ∇·(k_l α_f ∇T_l) + α_eff G T_l = (cap/Δt_sub) T_l,prev + α_phys G T_e + α_phys C_l S_pc − mask·q_gas

      - α_f at faces is the *minimum* of the two cells (`localMin`). Heat therefore does not diffuse from metal into a gas cell through a face with little metal.
      - G T_l is implicit. T_e is taken from the previous sub-step, so the coupling is split, first-order in Δt_sub.
      - The phase-change sink is explicit, from the latest `mixture.correct()`.
   3. **Clamp** T_l to its bounds. Inactive (gas) cells are set to the ambient temperature. The energy removed or added by the clamp is accumulated as `clampEnergyCorrection` (`:1610–1636`).
   4. **Electron properties** at the new T_l (`electronThermalConductivity()`, `:1889–1940`; `electronHeatCapacity()`, `:1942–1981`):
      - k_e = min(k_e0 T_e/max(T_l, 1), `keMax`) when `ke0` is given, otherwise C_e D_e.
      - C_e = max(C_e(T_e), 1e4), from a `Function1` (polynomial or table) or a constant.
   5. **Electron equation** (`solveElectronEquation()`, `:890–954`), implicit in T_e:

      (C_e α/Δt_sub) T_e − ∇·(k_e α_f ∇T_e) + α_eff G T_e = (C_e α/Δt_sub) T_e,prev + α_phys Q_laser + α_phys G T_l
   6. **Clamp** T_e; the energy correction uses the internal energy ∫C_e dT, not C_e T_e (`:1660–1683`).
   7. **Stop early** when max|T_e − T_l| falls below `innerCouplingResidualTol` (`:1686–1690`). The default is −GREAT, which means never. Every case sets 1e-4.

      The quantity tested is the difference between the two temperatures, **not** the change between sweeps. So the sweeps stop early only where T_e and T_l agree within 1e-4 K everywhere, in practice only near equilibrium. Otherwise all 3 sweeps run (Part 2, §2.8, finding 5).

5. **Transport with the metal** (`addTemperatureAdvection()`, `:743–800`), added to both equations when `advectTemperatures` is on (the default):
   - **Default, `temperatureAdvectionFlux metal`:** advective form with the metal volume flux α φ from the MULES solve, C[∇·(αφ T) − T ∇·(αφ)]. Heat moves only with metal, so a gas face cannot carry cold gas temperature into hot metal.
   - **Older option, `mixture`:** uses the mixture flux φ. In the mesh study it made the film momentum depend on the mesh by about 6 % per level (fix 8 in [CODE_REVIEW.md](../CODE_REVIEW.md)).

6. **Energy audit and output** (`updateEnergyTracking()`, `:1265–1297`; `checkEnergyConservation()`, `:1194–1223`). Compare the change of ∫α(½γT_e² + C_l T_l) dV with the inputs, and warn outside the tolerance.

## Role of `TEqn.H`

`TEqn.H` runs just before `ttm.solve` in each outer iteration. It does two things:
- It solves the temperature T of the gas (the mixture energy equation in gas cells), and keeps T equal to T_l in cells that are mostly metal, blended over a band around α = 0.9 (`:833–870`).
- It computes `gasMetalHeatFlux`, the heat the hot metal gives to the gas through the interface (`:356–520`, `:898–1082`), which the lattice equation then removes. The flux limiters at `:905–1048` feed any reduction back into the gas temperature, so the gas never gains more than the lattice loses.

The gas temperature does not act back on the flow, because the gas is incompressible (`rhoConst`).

## Notes

- **Units of the phase-change term.** `phaseChangeSource` holds −(latent power density)/C_l [K/s]: in `twoPhaseMixtureThermo.C:1540–1541`, rate = q_latent/C_l and phaseChangeSource = −rate. The lattice equation multiplies it back by C_l (`:858`).
- **Tests** ([VERIFICATION.md §2.1](../VERIFICATION.md)):
  - a 1-D column against an independent finite-difference code (`tools/ttm_fd_1d.py`): peak T_e within 0.5 %, time at which T_e and T_l meet within 0.8 %;
  - transport of a film moving as a whole at −170 m/s: heat change −0.06 % in 90 ps with the metal flux, against −3.0 % with the mixture flux.
- **Known biases:**
  - the Drude k_e underestimates the conductivity at high T_e, so the surface runs about 7–19 % too hot (Hobmaier et al. 2026);
  - C_e = 318 T_e keeps rising past the first-principles peak of about 2.29 MJ/(m³ K) near 12,000 K.

  In the 1-D sensitivity sweep at 332 mJ/cm², capping C_e at that peak and raising G by a factor of 1.5 each changed the launch speed by less than 1 %, while doubling k_e0 changed it by −29 % ([VALIDATION.md §5.2](../VALIDATION.md)).

---

# Part 2: `twoTemperatureModel.C` in full

Every function, input, branch and check, in code order. `TEqn.H` is covered separately, in [02a_TEqn.md](02a_TEqn.md) (to be written next).

## 2.1 Functions and who calls them

| Function | Lines | Called by | Purpose |
|---|---|---|---|
| constructor | `:45–511` | `createFields.H` (C25) | Reads the inputs, builds the `Function1`s and the Kapitza constants, validates. |
| `Te()`, `Tl()` | `:512–531` | everywhere | Return the fields; **fatal** if `validateFields()` fails. |
| `validateParameters()` | `:532–599` | constructor, `valid()` | Dimension checks (fatal); C_e, C_l, G, D_e ≤ 0 (fatal); range warnings; T < 0 anywhere (fatal). |
| `metalValidationThreshold()` | `:601–610` | masks, checks | `metalFractionCutoff`, defaulting to `metalFractionFloor` (1e-6). |
| `validateFields()` | `:611–655` | `Te()`, `Tl()`, `solve()` | False if T ≤ 0 or non-finite in any cell or boundary face whose α ≥ that threshold. |
| `metalActiveMask(cutoff)` | `:657–694` | `solve()` | Ramp mask m = clamp((α − max(cutoff − w, 0))/w, 0, 1), w = `metalAmbientBlendWidth` (1e-3). If w ≤ SMALL, a step at the cutoff. |
| `clampedMetalFraction()` | `:696–702` | energy integrals | clamp(α, 0, 1). |
| `applyTemperatureBounds(...)` | `:704–741` | `solve()` start and end | See 2.4. |
| `addTemperatureAdvection(eqn, T, C, cap)` | `:743–800` | both equations | See 2.5. |
| `solveLatticeEquation(...)` | `:802–888` | `solve()` | Implicit T_l equation; uses `fvSolution.solvers.Tl`. |
| `solveElectronEquation(...)` | `:890–954` | `solve()` | Implicit T_e equation; uses `fvSolution.solvers.Te`. |
| `couplingEnergy(q_gas, Δt)` | `:956–973` | `solve()` | ∫ pos(α − cutoff) q_gas dV · Δt, the same cells as the lattice sink. |
| `electronInternalEnergy(T)` | `:975–1052` | audits, `compInterFoam.C` energy audit | ∫₀^T C_e dT' by 16-segment trapezoid when C_e is a `Function1` (exact for a linear C_e). For a constant C_e, it is C_e T. |
| `currentTotalEnergy()` | `:1054–1061` | `solve()` | ∫ clamp(α)(E_e + C_l T_l) dV. |
| `writeEnergyDiagnostics(...)` | `:1068–1163` | `solve()` | Only with `energyDiagnostics`. Accumulates laser and phase-change energy; warns if \|phase change / laser\| > 2. |
| `writeSolveStatistics(...)` | `:1165–1192` | `solve()` | Only with `temperatureDiagnostics`. Log of min/max T and the residual. |
| `checkEnergyConservation(...)` | `:1194–1223` | `solve()` | True if \|E − (E_prev + input)\|/(\|E_prev + input\| + SMALL) < `energyTol` (default `energyTolerance`, default 0.1). |
| `reportEnergyViolation(...)` | `:1225–1263` | `solve()` | Warning. Short if `energyAudit` is off; long (with τ_e = C_e/G, τ_l = C_l/G) if on. |
| `updateEnergyTracking(E)` | `:1265–1297` | `solve()` | Stores E as the previous energy. On the first call, or if time went backwards, resets the cumulative energies. |
| `electronSubCycleCount(Δt)` | `:1299–1376` | `solve()` | See 2.3. |
| `activeElectronSubCycles` / `plannedElectronSubCycles` | `:1378–1394` | `solve()`, diagnostics | The first records the count; the second only returns it. |
| `solve(Q, S_pc, q_gas)` | `:1395–1888` | main loop | See 2.6. |
| `electronThermalConductivity()` = `ke()` | `:1889–1940`, `:2249` | `solve()` | k_e = min(k_e0 T_e/max(T_l, 1), `keMax`) if `ke0` is given, otherwise C_e D_e. Internal cells only (see 2.8, finding 4). |
| `electronHeatCapacity()` | `:1942–1981` | `solve()` | C_e = max(C_e(T_e), 1e4) from the `Function1`, or max(constant, 1e4). |
| `electronPhononCoupling()` | `:1983–2040` | `solve()` | G = max(G(max(T_e, max(T_l, 1))), 0) from the `Function1`, or the constant. No upper clamp (an earlier 1e19 clamp was removed). |
| `gasMetalExchangeCoeffField()` | `:2042–2186` | `TEqn.H` | Gas–metal exchange coefficient; see [09](09_gas_metal_exchange.md). |
| `valid()` | `:2188–2209` | — | `validateParameters()`, `validateFields()` and the dimensions. |
| `write()` | `:2211–2247` | main loop | Verbose log only. T_e and T_l are written by `runTime.write()` (`AUTO_WRITE`). |
| `kl()` | `:2253–2329` | `solve()` | k_l = k_l0 · (T_th/T_l)^n for T_l > T_th (n ≠ 0). k_l0 is `kl`; without it, C_l D_e with a warning once. |

## 2.2 All inputs (`twoTemperatureProperties`)

| Key | Default | Notes |
|---|---|---|
| `Ce` | **required** | A constant, or a `Function1` sub-dictionary. **Fatal** if it is ≤ SMALL at `minTe` or `maxTe`. The constant `Ce_` is set to C_e(`referenceTemperature`), which defaults to the ambient temperature and is clamped into [minTe, maxTe]. It is used only for the range warning and τ_e. |
| `G` | **required** | A constant, or a `Function1`. **Fatal** if it is ≤ SMALL at `minTl`, `maxTl` or the ambient temperature. `G_` = G(ambient). |
| `gasMetalExchangeCoeff` | **required** | A constant, a `Function1` of T_l, or a sub-dictionary with `type kapitza`. See 2.7. |
| `Cl` | 2.3e6 J/(m³ K) | The cases set 2.5e6. |
| `De` | 1e-4 m²/s | Used for k_e = C_e D_e without `ke0`, and for k_l without `kl`. |
| `ke0`, `keMax` | none, GREAT | Drude k_e. |
| `kl` | C_l D_e (with a warning) | **Fatal** if ≤ 0. |
| `klHighTThreshold`, `klExponent` | 1000 K, 0.5 | Lattice conductivity falls as T_l^(−0.5) above 1000 K by default. |
| `ambientTemperature` | `minTe`, which defaults to 300 | Temperature set in inactive (gas) cells. |
| `minTe`, `maxTe` | 300, 50,000 K | Electron bounds. |
| `minTl`, `maxTl` | `minTe`, `maxTe` | Lattice bounds. |
| `metalFractionFloor` | 1e-6 | α_eff = max(α, floor). The cases set 1e-9. |
| `metalFractionCutoff` | = floor | Equation and validation threshold. The cases set 1e-6. |
| `metalAmbientBlendWidth` | 1e-3 | Width of the ramp mask. |
| `electronSubCycles` | 1 | The cases set 4. |
| `maxElectronDeltaT` | none | Time or dimensionless; other dimensions are **fatal**. See 2.8, finding 1. |
| `minElectronSubCycles` / `maxElectronSubCycles` | 1 / 0 (no cap) | The cases set 2 and 20. |
| `nInnerCouplingSweeps` | 1 | The cases set 3. |
| `innerCouplingResidualTol` (aliases `…Tolerance`, `innerCouplingReductionTol`, `…Tolerance`, tried in that order) | −GREAT (never stop early) | The cases set 1e-4 K; see finding 5. |
| `advectTemperatures` | true | Advect T_e and T_l with the material. |
| `temperatureAdvectionFlux` | `metal` | `metal` (αφ, needs `alphaPhi10`, **fatal** if absent) or `mixture` (φ); anything else is **fatal**. |
| `energyTol` / `energyTolerance` | 0.1 | Model audit. Also read by `createFields.H` for the solver audit. |
| `energyDiagnostics` | false | Extra integrals and log. |
| `temperatureDiagnostics` | `verbose` | Statistics log. |
| `energyAudit` | `verbose` | Long or short violation warning. |
| `gasMetalCutoffTemperature` | 0 (off) | Exchange set to 0 where T_l ≥ this. Negative values are clamped to 0 with a warning. The cases set 3560 K. |
| `minMetalFractionForExchange` | 0 (off) | Exchange set to 0 where α < this. Clamped to [0, 1] with a warning. |

The two temperature fields `Te` and `Tl` are `READ_IF_PRESENT` and `AUTO_WRITE`, with a default of 300 K.

## 2.3 Electron sub-cycle count (`:1299–1376`)

1. n = `electronSubCycles` (default 1).
2. If `maxElectronDeltaT` is present:
   - read it as a time (a dimensionless value is reinterpreted as seconds);
   - **if it is > SMALL**, n = max(n, ⌈Δt/Δt_e,max⌉).
3. n = max(n, `minElectronSubCycles`, 1).
4. If `maxElectronSubCycles` > 0, n = min(n, that cap).
5. Return max(n, 1). The sub-step is Δt_sub = Δt/n.

## 2.4 Temperature bounds (`applyTemperatureBounds`, `:704–741`)

With m the ramp mask (2.1) and T_amb clamped into [minTl, maxTl]:
- T_e ← m · clamp(T_e, minTe, maxTe) + (1 − m) T_amb.
- T_l ← m · max(T_l, minTl) + (1 − m) T_amb.
- Then, in cells with m > threshold, T_l ← clamp(T_l, minTl, maxTl).

This is applied at the start of `solve()` and again at its end (`:1825`). The energy it removes at the end is added to `clampEnergyCorrection` (`:1826–1827`).

## 2.5 Advection term (`addTemperatureAdvection`, `:743–800`)

- **`metal`:** adds C [∇·(αφ T) − T ∇·(αφ)] to the equation, with αφ = `alphaPhi10` and the scheme `div(phi,Te)` or `div(phi,Tl)`.
  - In the lattice equation C = C_l (a uniform field).
  - In the electron equation C = C_e(T_e).
- **`mixture`:** adds cap [∇·(φ T) − T ∇·φ], with cap the α-weighted capacity of the equation.
- It is added only if `advectTemperatures` is on and a field `phi` is registered.

## 2.6 `solve(Q_laser, S_pc, q_gas)` step by step (`:1395–1888`)

1. **Field check** (`:1402–1409`): **fatal** if T is ≤ 0 or non-finite in a metal cell.
2. **Metal fractions** (`:1418–1439`):
   - α_eff = clamp(α, max(floor, VSMALL), 1);
   - α_phys = clamp(α, 0, 1).
3. **Bounds** read (`:1441–1464`); diagnostic switches read (`:1466–1477`).
4. **Baseline energy** (`:1479–1495`): apply the bounds with the ramp mask, then E_prev = `currentTotalEnergy()`. This is taken *after* the bounds, so a change of α between steps does not appear as an error.
5. **Sub-cycles:** n from 2.3; Δt_sub = Δt/n.
6. **Inputs of the step** (`:1541–1554`):
   - E_laser = ∫ α_phys Q dV Δt;
   - E_pc = ∫ α_phys C_l S_pc dV Δt;
   - E_gas = `couplingEnergy`;
   - input = E_laser + E_pc − E_gas.
7. **Sweeps** s = 1 … `nInnerCouplingSweeps`. Each sweep starts from the **old-time** T_e and T_l. For each sub-cycle k = 1 … n:
   1. G ← `electronPhononCoupling()`, k_l ← `kl()`, at the current iterate.
   2. **Lattice equation** (`:802–888`). Active mask a = pos(α_phys − cutoff), inactive = 1 − a.
      - Capacity: cap_l = (α_eff a + (1 − a)) C_l.
      - Equation:

        cap_l/Δt_sub · T_l − ∇·( interpolate(k_l) · localMin(α_eff) ∇T_l ) + α_eff a G T_l = cap_l/Δt_sub · T_l,prev + α_phys a G T_e + α_phys a C_l S_pc − a q_gas

      - Plus advection (2.5). Then relax and solve.
      - The gas sink q_gas is **not** weighted by α. It is per unit cell volume, as `TEqn.H` adds it to the gas (comment `:850–856`).
      - A former relaxation term Sp(C_l/τ_evap) was removed. It doubled the heat capacity of evaporating cells at Δt = 1 ps (comment `:859–867`).
   3. **Clamp T_l** (`:1622–1648`):
      - T_l ← zero-mask · clamp(T_l) + (1 − zero-mask)(m · max(T_l, minTl) + (1 − m) T_amb), where zero-mask = pos(m − VSMALL);
      - ΔE = ∫ α_phys C_l (T_l,before − T_l,after) dV is added to `clampEnergyCorrection`;
      - T_l,prev ← T_l.
   4. k_e ← `electronThermalConductivity()`, C_e ← `electronHeatCapacity()`.
   5. **Electron equation** (`:890–954`). The same mask a; cap_e = C_e (α_eff a + (1 − a)).

      cap_e/Δt_sub · T_e − ∇·( interpolate(k_e) · localMin(α_eff) ∇T_e ) + α_eff a G T_e = cap_e/Δt_sub · T_e,prev + α_phys a Q_laser + α_phys a G T_l

      Plus advection with C = C_e. Then relax and solve.
   6. **Clamp T_e** (`:1667–1683`):
      - T_e ← m · clamp(T_e, minTe, maxTe) + (1 − m) T_amb (here T_amb is **not** clamped into the lattice bounds);
      - the energy change uses ∫ α_phys (E_e(before) − E_e(after)) dV;
      - T_e,prev ← T_e.
   7. After all sub-cycles: residual = max\|T_e − T_l\|. Stop the sweeps if 0 < tol and residual < tol.
8. **Verbose summary** (`:1700–1823`): laser power, coupling, gas loss, clamp power, metal velocity, maximum p and recoil, averages. Output only.
9. **Final bounds** (`:1825–1827`), with their energy added to the clamp correction.
10. **Audit** (`:1830–1862`):
    - E = ∫ α_phys (E_e(T_e) + C_l T_l) dV;
    - net input = input − clamp correction;
    - `checkEnergyConservation`; on failure, `reportEnergyViolation` (a warning).

    The advection terms are not part of the input. On a fixed domain with the metal inside, they move energy without creating it, but their advective (non-conservative) form is not exactly conservative [UNCERTAIN: size not measured].
11. `updateEnergyTracking(E)`. Clamp-energy log if `energyDiagnostics` is on. `writeSolveStatistics`.

**What the sweeps do.** Each sweep restarts from the old-time values. The only thing that changes between sweeps is the property evaluation: G, k_l, k_e and C_e are recomputed from the iterate of the previous sweep. Three sweeps are therefore a fixed-point (Picard) iteration on the temperature-dependent properties over the whole step.

## 2.7 Gas–metal exchange coefficient (`:279–476`, `:2042–2186`)

`gasMetalExchangeCoeff` takes one of three forms:
- a constant;
- a `Function1` of T_l;
- a sub-dictionary with `type kapitza`.

The Kapitza form reads `Z_metal` (2.3e7), `Z_gas` (383), `cEff`, and `maxTemperature` (0, meaning no cap). If `cEff` ≤ SMALL, it is derived in this order:
1. Debye mean of `cL_*` and `cT_*`, v = (⅓(1/c_L³ + 2/c_T³))^(−1/3), averaged over the metal and the gas;
2. otherwise Z/ρ from `rho_metal` and `rho_gas`;
3. otherwise **fatal**.

Per cell:
- τ = 4z/(1 + z)², with z = Z_gas/Z_metal;
- h = (π²/30) k_B⁴/(ħ³ c_eff²) · τ · T_l³ (T_l capped at `maxTemperature` if that is set);
- coefficient = h/δ, with δ = V/(\|∇α\| V);
- set to 0 if \|∇α\| V^(1/3) < SMALL, or if α or 1 − α is ≤ floor.

Afterwards, for every form, the coefficient is set to 0 where T_l ≥ `gasMetalCutoffTemperature` or α < `minMetalFractionForExchange`. How `TEqn.H` turns this coefficient into the flux q_gas is in [09](09_gas_metal_exchange.md).

## 2.8 Findings from this reading

These are statements about the code; none of them has been tested by a run in this session, because OpenFOAM is not installed in the current container.

1. **`maxElectronDeltaT` is silently ignored in every case.**
   - `:1352` applies the limit only `if (maxElectronDt > SMALL)`.
   - In OpenFOAM v2406, `SMALL` is `doubleScalarSMALL = 1.0e-15` (`src/OpenFOAM/primitives/Scalar/doubleScalar/doubleScalar.H`, mapped to `SMALL` for double precision in `scalar/scalar.H`).
   - The cases set `maxElectronDeltaT 1e-15`. The two literals are the same double, so the comparison is false.
   - The electron (and lattice) sub-step is therefore Δt/4 throughout, not ≤ 1 fs. [MODEL.md §4](../MODEL.md) says "the sub-step is therefore 1 fs or less during stage 1 … but Δt/20 later". The code does Δt/4 in both stages: 2.5 fs at Δt = 10 fs, 250 fs at Δt = 1 ps.
   - The equations are implicit, so this is a question of accuracy, not stability. **Its effect on T_e, T_l and the launch speed is not known.**
   - The 1-D comparison with the finite-difference code (peak T_e within 0.5 %) was made with this behaviour in place. That comparison bounds the error for that column, at the time steps it used. [UNCERTAIN: whether those time steps match the 2-D runs.]
   - Fix options, which are your decision:
     - compare with `VSMALL` or with 0 in the code;
     - or set the value slightly above 1e-15 in the cases;
     - then rerun the 1-D column to measure the effect.
2. **The lattice conductivity is temperature-dependent in all cases.** `klExponent 0.5` makes k_l = 4.5 (1000/T_l)^0.5 above 1000 K. The physics summary of this model used to state a constant 4.5. It has been corrected above.
3. **The cases differ in C_e, G and k_e.**
   - Mesh study: 318 T_e, G flat at 2.5e18, Drude k_e.
   - Axisymmetric case: 630 T_e, G up to 1e20, Drude k_e.
   - 1-D columns: 630 T_e, G up to 1e20, k_e = C_e D_e (no `ke0`).
   - Results quoted for one case do not carry over to another without that caveat.
4. **Boundary values of k_e, C_e and G.**
   - These fields are built with uniform values (1.0 W/(m K) for k_e, the constants for C_e and G), and only the **internal** cells are recomputed; `correctBoundaryConditions()` on their calculated patches keeps the uniform value.
   - The face conductivity on a boundary face is therefore that uniform value, not the cell's value.
   - With zero-gradient temperature conditions this makes no difference. With a fixed-value temperature condition on a metal-touching patch it would. [UNCERTAIN: whether any case has such a patch; not checked.]
5. **The sweep stop test measures T_e − T_l, not convergence.**
   - `residual = max|T_e − T_l|` (`:1686`), compared with `innerCouplingResidualTol` (1e-4 K in the cases). The case comment calls it "convergence tolerance of the sweeps".
   - It is satisfied only where electrons and lattice are in equilibrium to 1e-4 K everywhere.
   - During heating, 3 sweeps always run, whether or not the properties have converged. After equilibrium the sweeps can stop after the first.
   - A convergence test would compare successive sweeps.
6. **`Ce_` and `G_` are evaluated at the reference temperature.** When C_e and G are `Function1`s, the constants are their values at the reference temperature (C_e) or the ambient temperature (G). They are used only for the range warnings and the τ_e, τ_l estimates in the violation message, never in the equations.

## 2.9 Values in the cases (`system/controlDict.twoTemperatureProperties`)

| Key | `fsLIFT_332mJ_Ti_meshStudy` | `fsLIFT_332mJ_axisymmetric` | `column1D_laser_TTM`, `column1D_galilean_test` |
|---|---|---|---|
| `Ce` | polynomial 318 T_e | polynomial 630 T_e | polynomial 630 T_e |
| `G` | table, 2.5e18 from 1000 K | table, 1e18 at 300 K rising to 1e20 at 20,000 K | as axisymmetric |
| `ke0` | 18.9 | 18.9 | — (k_e = C_e D_e) |
| `kl`, `klHighTThreshold`, `klExponent` | 4.5, 1000, 0.5 | same | same |
| `Cl`, `De` | 2.5e6, 1e-4 | same | same |
| `minTe`, `maxTe`, `maxTl` | 200, 50,000, 50,000 | same | 200, 18,000, 10,000 |
| `electronSubCycles`, `maxElectronSubCycles`, `maxElectronDeltaT` | 4, 20, 1e-15 (ignored, finding 1) | same | same |
| `nInnerCouplingSweeps`, `innerCouplingResidualTol` | 3, 1e-4 | same | same |
| `minElectronSubCycles` | 2 | 2 | 2 |
| `temperatureAdvectionFlux` | metal | metal | metal |
| `minMetalFractionForExchange` | 0.5 | 0.5 | 0.5 |
| `metalFractionFloor`, `metalFractionCutoff` | 1e-9, 1e-6 | same | same |
| `gasMetalExchangeCoeff` | Kapitza, cutoff 3560 K | same | same |
