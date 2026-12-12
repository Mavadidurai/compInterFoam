# 0. Time step and order of operations

Source at commit `4fbae97` (unchanged in `src/` at `bbdcfbb`). Main file: `src/compInterFoam.C`; fields and models are constructed in `src/createFields.H`.

This is the summary. For every block, input key, default and check of these two files, see [00a_main_program_and_fields.md](00a_main_program_and_fields.md).

## What it does

`compInterFoam` advances, in one time step, the following in order:
- the laser source;
- the volume fraction of metal α;
- the two temperatures T_e and T_l;
- the phase change;
- the recoil and trapped-vapour pressure;
- the momentum and pressure equations.

The time step is set by two Courant limits and an upper bound, `maxDeltaT`, which the run driver changes in stages.

## Algorithm

**Before the time loop** (`compInterFoam.C:1518–1588`):
1. Create the time, the mesh and the fields (`createFields.H`). This constructs:
   - the laser model;
   - the two-temperature model;
   - the mixture thermophysics;
   - the advanced interface capturing (recoil and pocket);
   - the optional enhanced-physics models;
   - the explosive-boiling model.
2. Check incompatible switches. Explosive boiling needs the advanced interface capturing (`:1537–1543`).
3. Read the time controls, compute the Courant number and set the initial time step (`:1559–1561`).

**Each time step** (`while (runTime.run())`, `:1589`):

1. **Mesh.** If the mesh was re-read, recompute `gh`, `p_rgh` and, on a topology change, the fluxes (`:1592–1606`). The cases use a fixed mesh, so this does nothing there.

2. **Time step** (`:1608–1669`).
   - Flow Courant number Co (`CourantNo.H`).
   - Interface Courant number Co_α, over cells with 0.01 < α < 0.99:

     Co_α = ½ max( Σ_faces|φ| / V ) Δt   (`:1620–1636`)
   - New step:

     f = min(maxCo/Co, maxAlphaCo/Co_α)
     Δt_new = min( min(f, 1 + 0.1 f, 1.2) Δt, maxDeltaT )   (`:1643–1667`)

     So the step can grow by at most 20 % per step.
   - `maxDeltaT` is set per stage by `tools/run_case.sh`: 10 fs to 2 ps, 1 ps to 1 ns, 2.5 ps after.

3. **Advance time** (`++runTime`, `:1670`).

4. **Laser source** Q_laser for the new time (`laser.update(); laser.correct(); laser.source()`, `:1674–1677`). It is handed to the mixture (`mixture.setQLaser`). See [01_laser.md](01_laser.md).

5. **Explosive boiling, start of step** (only when `explosiveBoiling.enabled`, `:1698–1705`). Mark the superheated glass-side layer from the state at the start of the step, and set this step's conversion rate. See [08_explosive_boiling.md](08_explosive_boiling.md).

6. **PIMPLE outer loop** (`while (pimple.loop())`, `:1710`). In each outer iteration:
   1. `mixture.correct()`: properties and phase-change rates from the current α, T_l ([04_phase_change.md](04_phase_change.md)).
   2. **α transport with sub-cycling** (`compressibleAlphaEqnSubCycle.H` → `alphaEqn.H`), with the mass sinks of `alphaSuSp.H` ([03_interface_transport.md](03_interface_transport.md)).
   3. `transportModel.correctPhasePhi()`, then `mixture.correct()` again with the new α.
   4. **Two-temperature solve**, `nThermalCouplingIter` times (default 1): assemble the sources (`TEqn.H`), then `ttm.solve(QLaser, phaseChangeSource, gasMetalHeatFlux)` ([02_two_temperature.md](02_two_temperature.md)).
   5. **Latent-heat iteration** (explosive boiling only, final outer iteration, `:1758–1795`). Recompute the latent heat at the new T_l and re-solve T_l, until the latent power changes by less than `latentTolerance` (default 1e-4), at most `latentCorrectors` (default 20) times.
   6. **Enhanced physics** (`liftPhysics->updateAll`, `:1801–1815`). Off in the cases ([10_enhanced_lift_physics.md](10_enhanced_lift_physics.md)).
   7. `mixture.correct()`, then **recoil and pocket pressure**: `calculateRecoilPressure()` ([05_recoil.md](05_recoil.md), [06_vapour_pocket.md](06_vapour_pocket.md)).
   8. **Momentum predictor** (`UEqn.H`).
   9. **Pressure correctors** (`while (pimple.correct())`): `calculateRecoilPressure()` again, then `pEqn.H` ([07_momentum_pressure.md](07_momentum_pressure.md)).
   10. Transport-model correction when `pimple.turbCorr()` ([11_transport_model.md](11_transport_model.md)).

7. **After the outer loop** (`:1856–1869`). Optional droplet breakup (off), then the final `mixture.correct()`.

8. **Energy audit** (`:1870–2035`).
   - Lattice and electron internal energy: the electron energy is the integral of C_e dT, i.e. ½ γ T_e² for C_e = γ T_e.
   - The kinetic energy, and the laser energy in and the latent energy out during the step.
   - The flux of energy through open boundaries.
   - A warning when the per-step balance does not close, with tolerances set in `controlDict`.

9. **Explosive-boiling report and writing** (`:2042–2063`).
   - The per-step balance line.
   - At a write time the layer is marked once more from the end-of-step state, so the written `explosiveLayer` belongs to the written α and T_l.
   - Then `laser.write()`, `ttm.write()` and `pInterfaceCapturing->write()`.

## Notes

- **Coupling within a step** is a partitioned (sequential) scheme. α, T and p are solved one after another and coupled only through the PIMPLE outer iterations: `nOuterCorrectors` is 3 in the mesh-study case.
- **Order of phase change and temperature.** The phase-change rate used by α in an outer iteration comes from `mixture.correct()` at the T_l of the previous iteration. The latent heat in `ttm.solve` uses the same rate.
- **The recoil is computed twice per outer iteration**: once before the momentum predictor and once in each pressure corrector. Its pressure therefore sees the latest α.
- **Parallel runs:** every global quantity uses `gSum`/`gMax`/`reduce`. A serial and a 3-process run of a 1-D column differ by up to 8 K in the film temperature at 0.5 ps; this was found during the near-critical work, and its cause is not established. This is not yet investigated or written up elsewhere [UNCERTAIN: whether the automatic decomposition of the 2-D runs is affected].
