# 1. Laser energy deposition

Source at commit `4fbae97`. Files: `src/femtosecondLaserModel.C` (2,465 lines), `src/femtosecondLaserModel.H`. Inputs: `constant/laserProperties` (documented in [USER_GUIDE.md §4.1](../USER_GUIDE.md)). Equations: [MODEL.md §3](../MODEL.md).

## What it computes

The volumetric heat source Q_laser(x, t) [W/m³] that the electrons absorb in one time step [t − Δt, t]. The pulse is Gaussian in time and in radius, and is attenuated exponentially (Beer–Lambert) along the beam inside the film. The source is then rescaled so that its volume integral equals the energy the pulse delivers in that step.

## Algorithm

Called once per time step from the solver (`laser.update(); laser.correct(); laser.source()`, [00_solver_loop.md](00_solver_loop.md), step 4). The work is in `calculateSource()` (`:2001–2396`), cached per step by `sourceValid_`.

1. **Constructor: inputs, checks and the peak intensity** (`:100–412`).
   - Read `pulseEnergy` E, `pulseWidth` τ (full width at half maximum), `spotSize` (1/e² diameter, w = spotSize/2), `focus`, `direction`, `absorptionCoeff` α, `reflectivity` R (or `transmission`), `beamCoverage` and `maxVolumetricSource`.
   - Clamp R and the transmission to [0, 1] (`:170–206`).
   - Compute the peak intensity from the energy (`:334–343`):

     I₀ = E / N,  N = (π w²/2) · τ √π/(2 √ln 2)   (`pulseNormalizationFactor()`, `:648–668`)

     Here π w²/2 is the area integral of the Gaussian spot exp(−2r²/w²), and τ√π/(2√ln2) is the time integral of the Gaussian pulse.
   - Warn outside 0.1 fs–10 ps, 100 nm–2 µm and 1e17 W/m² (`checkPhysicalBounds()`, `:620–646`). These are warnings only.

2. **Time window of the step** (`calculateSource`, `:2001–2100`).
   - Overlap of [t − Δt, t] with [`laserStartTime`, `laserEndTime`]. No overlap means a zero source and return.
   - For a single pulse, the centre is `pulseCenterTime` if given, otherwise `laserStartTime` + min(3σ, half the window) (`singlePulseCentre()`, `:603–617`), with σ = τ/(2√(2 ln 2)).
   - A pulse already completed returns at once.

3. **Temporal weight of the step** (`evaluateTemporalEnvelope()`, `:1227–1348`). The exact integral of the Gaussian over the step:

   ∫ exp(−(t' − t_c)²/(2σ²)) dt' = σ√(π/2) [erf((b − t_c)/(√2σ)) − erf((a − t_c)/(√2σ))]   (`gaussianWindowIntegral()`, `:938–957`)

   Two values come out of it:
   - the step-averaged temporal factor (`temporalAverage` = integral/Δt, clamped to [0, 1]);
   - the energy expected in the step (`expectedEnergy`).

4. **Spatial weighting, cell by cell** (`applySpatialWeighting()`, `:1350–1838`). For every cell in a search box around the beam:
   1. **Metal or gas.** The cell counts as metal when α > `metalFractionTol`, or, without α, when it lies inside the film's y-range (`:1619–1640`).
   2. **Radius from the beam axis:** R = |r − (r·d)d| with r = x − focus. Spatial factor exp(−2R²/w²) (`calculateGaussianIntensity()`, `:670–682`).
   3. **Path through the cell along the beam:** s_in, s_out from the projections of the cell's points on the beam direction, measured from the entry point. Inside the film they are measured from the film's entry face, so the attenuation counts depth into the metal (`:1676–1700`, `:1733–1742`).
   4. **Incident intensity** I = I₀ · temporalAverage · exp(−2R²/w²) · (1 − R_refl) · (1 − plasma shielding). The plasma shielding is 0 unless the plasma model writes `plasmaShielding`; it is off in the cases (`:1711–1730`).
   5. **Beer–Lambert:** the energy absorbed between s_in and s_out per unit length,

      q = I [exp(−α s_in) − exp(−α s_out)] / (s_out − s_in)   (`:1743–1764`)

      This is the exact cell average of α I e^(−αs), so it holds for cells thicker than the absorption depth 1/α (9.7 nm for Ti at 343 nm).
   6. **Optional cap** q ≤ `maxVolumetricSource` (`:1766–1775`).
   7. **Accumulate** the cell power q V α, with the metal fraction α as the weight. The two-temperature model deposits α·Q, so the integral is taken over α·Q (`:1776–1806`).
   8. **Reduce** the totals over all processors (`:1823–1832`).

5. **Rescale to the exact energy** (`:2286–2320`):

   P_desired = (E_step/Δt) · f_depositable · f_coverage
   - **f_depositable** (`depositableEnergyFraction()`, `:973–1057`) = (1 − R) · [1 − exp(−α h/|d_y|)], the share the film of thickness h can absorb. An optional gas absorption is split off.
   - **f_coverage** (`beamCoverageFraction()`, `:1059–1236`) is the share of the beam that falls into the mesh.
     - On an axisymmetric wedge it is exact: (θ/2π)(1 − exp(−2r_max²/w²)) (`:1088–1146`). It is a fatal error if the beam is not on the wedge axis.
     - On other meshes a bounding-box estimate is used. This is what makes the 1-D test columns receive their energy within 0.3 %.
   - The whole field is multiplied by P_desired/P_actual, limited so that the cap is not exceeded (`:2297–2318`).

6. **Energy audit and diagnostics** (`finalizePulseEnergyCheck()`, `:703–906`; `updateEnergyTracking()`, `:1925–1999`). The accumulated deposited energy is compared with the expected energy of the pulse, with relative and absolute tolerances (`pulseEnergyToleranceRel`, `pulseEnergyToleranceAbs`), and a warning is given otherwise.

## Notes

- **Why the rescale is needed.** The cell-by-cell Beer–Lambert sum misses energy where the film surface moves through partly filled cells and where the Gaussian is cut by the mesh edge. The rescale keeps the deposited energy exact, but it moves the error into the *distribution*: a cell can receive slightly more than its local Beer–Lambert share.
- **Tests** ([VERIFICATION.md §2.1](../VERIFICATION.md)):
  - energy deposited in a 1-D film, −0.2 %;
  - radial profile against exp(−2r²/w²), largest deviation 0.02 %;
  - 2-D mesh-study run, −0.06 % of the requested energy;
  - 1-D threshold column, absorbed energy within 0.3 % of the hand value (the remaining 0.3 % is the Gaussian averaged over the 0.25 µm column).
- **Optics inputs** (n = 1.7283, k = 2.8242 at 343 nm) are Johnson & Christy (1974), linearly interpolated: `tools/optics/ti_optics.py`, [VALIDATION.md §5.1](../VALIDATION.md).
- **Not represented:** the change of the optical constants while the electrons are hot (about 20,000 K at the peak), and reflection from the film's moving rear surface.
