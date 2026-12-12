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

---

# Part 2: implementation in full

Everything in `femtosecondLaserModel.C/H`, in code order. Part 1 above is the physics summary. This part adds:
- every input with its default;
- every branch (single pulse, pulse train, continuous wave, top-hat, scanning beam);
- every check;
- the per-pulse energy audit.

## 2.1 Functions and who calls them

| Function | Lines | Called by | Purpose |
|---|---|---|---|
| `forEachPulseWindow(start, end, period, onTime, f)` (anonymous namespace) | `:46–85` | `evaluateTemporalEnvelope`, `calculateSource` | Visits the windows [kP, kP + t_on] of a pulse train that overlap [start, end]. f returns false to stop. |
| constructor | `:95–408` | `createFields.H:637` | Reads the inputs, checks them, derives the film band and the peak intensity. |
| `update()` | `:413–421` | main loop | Moves the focus of a scanning beam (focus = initialFocus + v_scan t, only if \|v_scan\| > VSMALL) and invalidates the cached source. |
| `correct()` (header `:215`) | — | main loop | Sets `sourceValid_ = false` and calls `calculateSource()`. |
| `validateParameters()` | `:426–598` | `valid()` | Dimension and sign checks (all fatal); film-thickness sanity (warnings). |
| `singlePulseCentre(σ)` | `:603–617` | envelope, `calculateSource` | `pulseCenterTime` if given; otherwise t_start + min(½(t_end − t_start), 3σ). If σ ≤ VSMALL, the middle of the window. |
| `checkPhysicalBounds()` | `:620–646` | `valid()` | Range warnings; always returns true (the `ok = false` lines are commented out). |
| `pulseNormalizationFactor()` | `:648–668` | constructor | N = A_eff · t_eff (see 2.3). |
| `calculateGaussianIntensity(R)` | `:670–681` | spatial loop | exp(−2R²/w²); for a top-hat beam, 1 if R ≤ w, else 0. |
| `isInBeam(p, L_ax)` | `:684–700` | spatial loop | True if the radial distance R ≤ 3w and the axial coordinate lies in [−L_ax, L_ax]. |
| `finalizePulseEnergyCheck(context, t)` | `:703–905` | `calculateSource` | End-of-pulse energy audit (2.7). |
| `resetSourceField()` | `:908–933` | `calculateSource` | Creates the `Q_laser` field (not read, not written, owned by the model) on first use and zeroes it. |
| `gaussianWindowIntegral(a, b, t_c, σ)` | `:938–957` | envelope | σ√(π/2)[erf((b − t_c)/(√2σ)) − erf((a − t_c)/(√2σ))]; 0 if σ ≤ 0. |
| `effectiveTransmission(R)` | `:959–971` | spatial loop, depositable fraction | `transmission` if it is ≥ 0, otherwise 1 − R; limited to [0, 1]. |
| `depositableEnergyFraction()` | `:973–1057` | rescale, audit | Share of the incident energy the film (and the gas) can absorb (2.5). |
| `beamCoverageFraction()` | `:1059–1225` | rescale, audit | Share of the beam that lies inside the mesh (2.5). |
| `evaluateTemporalEnvelope(a, b, Δt)` | `:1227–1348` | `calculateSource` | Time integral of the step, expected energy and average factor (2.4). |
| `applySpatialWeighting(Q, f_t)` | `:1350–1836` | `calculateSource` | Cell-by-cell Beer–Lambert source (2.6). |
| `emitDiagnostics(...)` | `:1839–1922` | `updateEnergyTracking` | Log output only; returns at once unless `verbose`. |
| `updateEnergyTracking(...)` | `:1925–1997` | `calculateSource` | Accumulates the energies of the step and the pulse (2.7). |
| `calculateSource()` | `:2001–2394` | `correct()`, `source()`, `activeThisStep()` | The per-step driver (2.4–2.6). |
| `source()` / `activeThisStep()` | `:2397–2407` | main loop | Call `calculateSource()` (a no-op when cached), then return. |
| `valid()` | `:2410–2414` | constructor | `validateParameters()`, then `checkPhysicalBounds()`. |
| `write()` | `:2417–2463` | main loop at write time | Verbose log of max Q and ∫Q Δt only. It writes **no** file. The written `Q_laser` is the mixture's copy (`twoPhaseMixtureThermo.C:79–81`, `AUTO_WRITE`), set by `mixture.setQLaser()` every step. |

## 2.2 All inputs (`constant/laserProperties`, merged with `controlDict` timing in `createFields.H`)

| Key | Default | Unit | Notes |
|---|---|---|---|
| `pulseEnergy` | **required** | J | Replaced if `peakIntensity` disagrees (2.3). |
| `pulseWidth` | **required** | s | Full width at half maximum. σ = τ/(2√(2 ln 2)). |
| `wavelength` | **required** | m | Range warning only; also passed to `enhancedLIFTPhysics`. |
| `spotSize` | **required** | m | 1/e² **diameter**; w = spotSize/2. |
| `direction` | **required** | — | Normalised; **fatal** if its magnitude is ≤ VSMALL. |
| `focus` | **required** | m | Beam axis point. |
| `laserEndTime` | **required** (here or in `controlDict`) | s | **Fatal** if ≤ `laserStartTime`. |
| `reflectivity` or `transmission` | one of the two is **required** | — | **Fatal** if both are missing. Each is clamped to [0, 1] with a warning. `transmission` ≥ 0 overrides `reflectivity`. |
| `peakIntensity` | derived | W/m² | If given and it differs from E/N by more than 5 %, **E is replaced** by I₀ N (warning). Otherwise I₀ = E/N. |
| `absorptionCoeff` | 5e6 | 1/m | The cases set it from n, k: 4πk/λ. |
| `gasAbsorptionCoeff` | 0 | 1/m | **Fatal** if < 0. 0 in all cases. |
| `maxVolumetricSource` | 0 (no cap) | W/m³ | max(0, value). 7e24 in the cases, about 9× the peak, so it does not act. |
| `initialFocus` | `focus` | m | Start point of a scanning beam. |
| `scanVelocity` | (0 0 0) | m/s | Scanning when the magnitude is > VSMALL. |
| `pulseFrequency` | 0 | 1/s | > SMALL selects the pulse-train branch. |
| `pulseDutyCycle` | 1 | — | Clamped to [0, 1] with a warning. The later fatal check of the same range therefore never fires. |
| `gaussianProfile` | true | — | false gives a top-hat of radius w. |
| `continuousLaser` | false | — | Continuous-wave branch. |
| `applyInterfaceTransmissionEverywhere` | true | — | If false, gas cells see no (1 − R) factor. |
| `pulseEnergyToleranceRel` / `Abs` | 0.01 / 1e-12 J | — | End-of-pulse audit. Negative values are clamped to 0 with a warning. |
| `laserStartTime` | 0 | s | **Fatal** if < 0. `controlDict` overrides it (`createFields.H` C23). |
| `pulseCenterTime` | none | s | Clamped into [start, end] with a warning. |
| `filmYMin` / `filmYMax` | none | m | Both or neither (**fatal** if only one). **Fatal** if min ≥ max. |
| `filmThickness` (preferred) or `filmThicknessExpected` | — | m | Used when the bounds are absent. **Fatal** if missing or ≤ 0. |
| `filmCenterY` | `initialFocus.y` | m | Centre of the derived band. |
| `filmThicknessTolerance` | 0.1 × expected | m | `validateParameters` warns if max − min differs from the given thickness by more than this. |
| `metalFractionCutoff` | 0.5 | — | α above which a cell counts as metal in the spatial loop. (`phaseChangeCoeffs` has a key of the same name; it is a different input.) |
| `beamCoverage` | `geometric` | — | `geometric` or `boundingBox`; anything else is **fatal**. |

## 2.3 Constructor (`:95–408`)

1. Read the members as listed in 2.2. All the mutable accumulators start at 0 or false. `lastTimeIndex_` is set to the current time index.
2. **Reflectivity and transmission** (`:170–218`): the requirement, then the clamping.
3. **Audit tolerances** (`:208–226`): negative values are clamped to 0.
4. **Pulse centre** (`:228–243`): clamped into [t_start, t_end].
5. **Film band** (`:245–312`).
   - If both explicit bounds are given, use them.
   - Otherwise derive [y_c − h/2, y_c + h/2] from the thickness and `filmCenterY`.
   - This band is the **initial** band. At every step the spatial loop replaces it by the live band of the α field (2.6, step 1). The initial band is still used by `depositableEnergyFraction()` and by the verbose focus-in-film check.
6. **Direction** (`:313–322`): normalised; fatal if it is zero.
7. **Duty cycle** (`:324–333`): clamped.
8. **Peak intensity** (`:334–369`). N = `pulseNormalizationFactor()`:
   - A_eff = π w² × (½ if Gaussian);
   - t_eff = τ × (√π/(2√ln 2) unless continuous wave);
   - N = A_eff · max(VSMALL, t_eff).

   The derived peak is I₀ = E/N. If `peakIntensity` is given and \|I_given − E/N\| > 0.05 E/N, then E := I_given N (warning). Otherwise the given I₀ is kept as is.
9. **`valid()`** (`:371–382`): fatal on any failed check in `validateParameters()`.
   - Dimensions of every input.
   - Values ≤ 0 for I₀, τ, λ, spot size and E.
   - Values < 0 for the gas coefficient and the cap.
   - t_start < 0, t_end ≤ t_start.
   - Duty cycle outside [0, 1].

   Then the range warnings: τ outside 0.1 fs–10 ps (skipped for continuous wave), λ outside 100 nm–2 µm, I₀ > 1e17 W/m².

## 2.4 `calculateSource()`: per-step driver (`:2001–2394`)

1. If `sourceValid_` is true, return (one evaluation per step).
2. `activeThisStep_ = false`; zero `Q_laser`. The step is [t − Δt, t].
3. **Time went backwards** (`timeIndex < lastTimeIndex_`, `:2040–2053`): reset all cumulative and per-pulse accumulators.
4. Branch flags:
   - single pulse = not continuous and f_rep ≤ SMALL;
   - pulse train = not continuous and f_rep > SMALL.
5. **Single pulse already completed** (`pulseCompleted_`): return with Q = 0.
6. Overlap of the step with the laser window: [max(t − Δt, t_start), min(t, t_end)].
7. **No overlap** (`:2080–2116`):
   - before the window: return;
   - after the window: run the end-of-pulse audit once (context `"post-pulse inactive window"`), set `pulseCompleted_`, return.
8. **Temporal envelope** (`evaluateTemporalEnvelope`, `:1227–1348`), three branches:
   - **Continuous wave:**
     - integral = overlap length;
     - E_exp = I₀ · A_eff · overlap (A_eff = πw², halved for a Gaussian).
   - **Pulse train:**
     - period P = 1/f_rep; t_on = max(SMALL, D · P);
     - each window's Gaussian is centred at its middle, windowStart + t_on/2;
     - for every window that overlaps the step, the clipped fraction is ½[erf((b − t_c)√(4 ln2)/τ) − erf((a − t_c)√(4 ln2)/τ)];
     - integral += fraction · σ√(2π); E_exp += E · fraction.

     So each window carries the energy E of one pulse **times the share of its Gaussian that lies inside the window**. With a short window that share is less than 1.
   - **Single pulse:**
     - t_c from `singlePulseCentre`;
     - integral = `gaussianWindowIntegral(step)`;
     - E_exp = E · integral(step) / integral(t_start, t_end).

     The pulse energy is normalised to the laser window, so all of E is delivered inside the window even if the window cuts the Gaussian.
   - In all branches: active ⇔ integral > VSMALL; temporal average f_t = integral/Δt, limited to [0, 1].
9. **Envelope inactive** (`:2147–2237`). For a single pulse, the step is "outside the pulse" if it lies outside t_c ± 5σ.
   - A warning is given if the step lies inside the active window but outside the pulse (the first time only, while the pulse is not completed).
   - A warning is also given if the laser should be on but the envelope is zero. For a pulse train this applies only if a window overlaps the step.
   - Return with Q = 0.
10. Verbose only: warnings if the focus is outside the mesh or outside the initial film band (`:2240–2270`).
11. **Spatial weighting** (2.6) gives the raw field and its metrics.
12. **Rescale** (`:2274–2326`):
    - If E_exp ≤ VSMALL or Δt ≤ VSMALL, zero everything.
    - Otherwise P_desired = (E_exp/Δt) · f_dep · f_cov and P_actual = Σ α Q V (raw).
    - scale = P_desired/P_actual, reduced to Q_cap/Q_max if a cap is set; applied only if \|scale − 1\| > 1e-6.
    - Warning if P_actual ≤ VSMALL while energy is expected.
13. Warnings (`:2331–2350`):
    - no cell in the beam;
    - beam cells but none in the film;
    - beam cells but the maximum source ≤ VSMALL.
14. `activeThisStep_ = (Q_max > VSMALL)`.
15. `updateEnergyTracking(...)` (2.7), then `sourceValid_ = true`.

## 2.5 Fractions used by the rescale

**f_dep = `depositableEnergyFraction()`** (`:973–1057`):
- T = `effectiveTransmission(R)`.
- h = initial film thickness. Path length ℓ = h/\|d_y\|, or h if d_y ≈ 0.
- a(x) = 1 − e^(−x), using x − x²/2 for x < 1e-6, and 0 for x ≤ VSMALL.
- f_film = a(α_abs ℓ).
- If `gasAbsorptionCoeff` > 0, the gas path runs from the mesh edge to the film face the beam enters through, and f_gas = a(α_gas ℓ_gas).
- f_dep = T f_gas + T (1 − f_gas) f_film, limited to [0, 1].

**f_cov = `beamCoverageFraction()`** (`:1059–1225`):
- A top-hat beam gives 1.
- **Wedge mesh** with `geometric`:
  - θ = 2 × the half-angle from the wedge patches' `cosAngle`;
  - r_max is the largest radial distance of a mesh point from the beam axis;
  - f_cov = θ/(2π) · (1 − e^(−2 r_max²/w²)).
  - **Fatal** if the beam is not parallel to the wedge axis (\|d × a\| > 1e-6) or the axis points are off the beam (r_min > 1e-6 r_max).
- **Other meshes, or `boundingBox`:**
  - project the 8 corners of the mesh bounding box onto two axes e₁, e₂ normal to the beam;
  - f_cov = ½[erf(√2 u_max/w) − erf(√2 u_min/w)] · ½[erf(√2 v_max/w) − erf(√2 v_min/w)].
  - The code comment notes that a focus near the bounds overestimates the coverage.

## 2.6 `applySpatialWeighting()` in full (`:1350–1836`)

1. **Live film band** (`:1403–1458`).
   - α is looked up by name, `alpha.metal`, falling back to `alpha1`.
   - The band [y_min, y_max] is the y-extent of the **points** of every cell with α > `metalFractionCutoff` (0.5), reduced over processors.
   - The code comment explains why cell points rather than centres are used: with centres, the band ended half a cell inside the film. After the rescale, the first film cell then received 7.6 % too little and the deeper cells 4.4 % too much.
   - If no cell exceeds the cut-off, the initial band is used.
2. **Search box** (`:1460–1487`).
   - Axial half-length L_ax = max(h/2, w, 3/α_abs, SMALL).
   - Box = focus ± (3w + L_ax \|d_i\|) in each direction.
3. **Entry point** (`:1509–1554`). The ray–box intersection of the beam with the mesh bounding box (slab method). The entry parameter is t_min if t_min > 0, otherwise ≤ 0.
4. **Film interval along the ray** (`:1555–1598`).
   - If d_y ≠ 0: s-interval between the planes y_min and y_max, starting at ≥ 0.
   - If d_y = 0: the whole ray, if the entry point lies inside the band.
   - Film entry offset = distance from the entry point to the face the beam enters (y_min if d_y ≥ 0, otherwise y_max).
5. The `plasmaShielding` field is looked up once (`:1603–1606`); it exists only if the plasma sub-model is on.
6. **Loop over cells** whose centre is inside the search box (`:1607–1809`):
   1. **In film:** centre inside the band; then overridden by α: α > cut-off means film, α < cut-off means gas (α equal to the cut-off keeps the band test).
   2. If not in the beam (`isInBeam`), skip. Gas cells are skipped when α_gas ≤ VSMALL.
   3. R = distance of the centre from the axis; spatial factor from `calculateGaussianIntensity(R)`.
   4. Absorption coefficient α_abs (film) or α_gas (gas).
   5. [s_in, s_out] = range of the cell's points projected on the ray from the entry point, s_in ≥ 0. For film cells it is clipped to the film interval; empty cells are skipped.
   6. Transmission T. For gas cells T = 1 if `applyInterfaceTransmissionEverywhere` is false.
   7. I = I₀ · f_t · spatial factor · T · max(1 − shielding, 0).
   8. Depths: film cells measure them from the film entry face (s − offset, ≥ 0); gas cells from the entry point.
   9. q = I [e^(−α s_in) − e^(−α s_out)]/max(s_out − s_in, VSMALL), and q ≥ 0.
   10. If q is finite and positive: cap at Q_cap (counting capped cells), store Q_cell = q. Add α Q V to the total, and to the film or gas total; track Q_max.
7. **Reduce** the counters and totals over processors (`:1824–1832`).

## 2.7 Energy bookkeeping

**Per step** (`updateEnergyTracking`, `:1925–1997`):
- E_step = ∫ Q dV · Δt. This is **not** weighted by α (see the notes).
- cumulative E += E_step; cumulative incident += E_exp.
- For pulsed operation, while depositing or tracking a pulse:
  - start tracking at the first active step, recording the start time and resetting the accumulators;
  - then accumulate the deposited energy (E_step), the incident energy (E_exp), the depositable expectation (E_exp f_dep f_cov) and the raw model energy (P_actual before the rescale × Δt).
- Film and gas cumulative energies are also kept.
- A former per-step check that could never fail was removed (comment `:1980–1982`).

**End of pulse** (`finalizePulseEnergyCheck`, `:703–905`). Called once, after the laser window. It does nothing for continuous wave or when no pulse is being tracked. If the expected energy is ≤ VSMALL, it resets the accumulators and returns.
- ratio = depositable/incident, limited to [0, 1]; configured depositable = E × ratio.
- Tolerance = max(`Abs`, `Rel` × max(depositable expectation, configured depositable)).
- Four checks, each a **warning**:
  - **raw model:** \|E_raw − E_dep,exp\| > tol. This is the only check that can catch an error in the Gaussian prefactor, the FWHM conversion or the absorption depth, because the rescale makes the deposited energy match by construction (comment `:768–774`);
  - **depositable:** \|E_dep − E_dep,exp\| > tol;
  - **configured:** \|E_dep − E_conf\| beyond the known gap between the two expectations, compared with tol;
  - **incident:** the same residual against the incident expectation.
- `pulseCounter_` is incremented and the accumulators are reset.

## 2.8 Notes found while writing this part

These come from reading the code; none of them has been tested.

1. **Mixed weighting in the audit.**
   - The rescale makes Σ **α** Q V equal to the target (`:1785–1798`).
   - The audit's E_step = ∫ Q dV Δt has **no** α (`:1939–1941`).
   - Where Q is non-zero in partly filled cells (0.5 < α < 1, or the gas branch), the deposited energy in the audit is therefore larger than the energy the two-temperature model receives (α Q).
   - With a sharp film (α = 0 or 1) the two agree. The magnitude for a diffuse interface has not been measured.
2. **Gas absorption is weighted by α.**
   - Gas cells have α ≈ 0, so their contribution to the rescaled integral, and the energy the two-temperature model deposits there, is near zero.
   - Meanwhile f_dep includes the gas share T f_gas in the target.
   - With `gasAbsorptionCoeff` > 0, the rescale would therefore push the gas share into the film cells. This is inactive in all cases (`gasAbsorptionCoeff 0`).
3. **Interface transmission applied to the gas.** f_dep multiplies the gas share by the interface transmission T, although the gas lies in front of the film interface. This is inactive in the cases for the same reason.
4. **The film geometry assumes a film normal to y.** The bands, the film interval and the path length use only the y-component of the beam direction. A beam not parallel to y is handled only through \|d_y\|.
5. **The end-of-pulse audit sees only the part after a restart.** On a restart mid-pulse, the accumulators start from 0 (they are not stored). The deposited and expected sums are both partial, so they remain comparable.
