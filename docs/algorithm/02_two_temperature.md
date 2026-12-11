# 2. Two-temperature model (electrons and lattice)

Source at commit `4fbae97`. Files: `src/twoTemperatureModel.C` (2,330 lines), `src/twoTemperatureModel.H`, and `src/TEqn.H`, which assembles the gas temperature and the gas–metal heat flux. Inputs: `twoTemperatureProperties` in `system/controlDict`. Equations: [MODEL.md §4](../MODEL.md).

## What it computes

The electron temperature T_e and the lattice temperature T_l of the metal. Weighted by the metal fraction α, with the metal moving at the velocity of the volume-of-fluid flux:

C_e(T_e) ∂T_e/∂t = ∇·(k_e ∇T_e) − G (T_e − T_l) + Q_laser
C_l ∂T_l/∂t = ∇·(k_l ∇T_l) + G (T_e − T_l) + C_l S_pc − q_gas

- **C_e(T_e):** electron heat capacity. The case uses 318 T_e J/(m³ K).
- **G(T_e):** electron–lattice coupling. The case uses a table capped at 2.5e18 W/(m³ K).
- **k_e:** electron conductivity, Drude form k_e0 T_e/T_l, with k_e0 = 18.9 W/(m K).
- **k_l:** lattice conductivity, 4.5 W/(m K).
- **C_l:** lattice heat capacity, 2.5e6 J/(m³ K).
- **S_pc:** the phase-change term ([04_phase_change.md](04_phase_change.md)).
- **q_gas:** the heat given to the gas ([09_gas_metal_exchange.md](09_gas_metal_exchange.md)).

## Algorithm

Called as `ttm.solve(QLaser, phaseChangeSource, gasMetalHeatFlux)` once per outer iteration, after `TEqn.H` ([00_solver_loop.md](00_solver_loop.md), step 6.4). Function `twoTemperatureModel::solve` (`:1395–1888`).

1. **Inputs, masks and bounds** (`:1402–1486`).
   - α_eff = clamp(α, `metalFractionFloor` = 1e-6, 1) for the capacities and diffusion; α_phys = clamp(α, 0, 1) for the sources.
   - Active mask = cells with α above `metalFractionCutoff` (`metalActiveMask()`, `:657–694`).
   - Bounds: T_e and T_l in [`minTe`, `maxTe`] (300 K and 50,000 K in the case), applied before the solve (`applyTemperatureBounds()`, `:704–741`).

2. **Number of electron sub-cycles** (`electronSubCycleCount()`, `:1299–1376`):

   n = max(`electronSubCycles`, ⌈Δt/`maxElectronDeltaT`⌉, `minElectronSubCycles`), optionally ≤ `maxElectronSubCycles`

   The sub-step is Δt_sub = Δt/n. The case sets `maxElectronDeltaT` 1e-15 s.

3. **Energy bookkeeping before the solve** (`:1530–1560`): laser energy ∫α_phys Q dV Δt, phase-change energy ∫α_phys C_l S_pc dV Δt, and the gas exchange. These feed the energy audit.

4. **Sweeps and sub-cycles** (`:1590–1690`). For `nInnerCouplingSweeps` (default 1), starting from the old-time values:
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
   7. **Stop early** when max|T_e − T_l| falls below `innerCouplingResidualTol` (`:1686–1690`).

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
