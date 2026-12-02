# Verification and validation report

This report collects all evidence on whether the solver and its results can be trusted. The current results are those of the mesh-study case with all fixes ([RESULTS.md §1](RESULTS.md#1-current-results-mesh-study-case-with-fixes-8-and-9)); the reference case `cases/fsLIFT_332mJ_axisymmetric` was run before the fixes of [CODE_REVIEW.md §1](CODE_REVIEW.md#1-defects-that-change-results) and its numbers are superseded. Where a section below still refers to the reference run, it says so. It is organised in the five levels used in computational science (code verification, solution verification, input validation, sub-model validation, system validation), and it states at each level what has been shown, how, and what has not.

The detailed test descriptions are in [VERIFICATION.md](VERIFICATION.md), the literature comparison in [LITERATURE.md](LITERATURE.md), the model in [MODEL.md](MODEL.md) and the result in [RESULTS.md](RESULTS.md). This report summarises them and adds the input validation against measured titanium data.

**Contents**

1. [Summary](#1-summary)
2. [Method](#2-method)
3. [Level 1: code verification](#3-level-1-code-verification)
4. [Level 2: solution verification](#4-level-2-solution-verification)
5. [Level 3: input validation](#5-level-3-input-validation)
6. [Level 4: sub-model validation](#6-level-4-sub-model-validation)
7. [Level 5: system validation](#7-level-5-system-validation)
8. [Literature evidence base](#8-literature-evidence-base)
9. [What can and cannot be claimed](#9-what-can-and-cannot-be-claimed)
10. [Validation plan](#10-validation-plan)
11. [References](#11-references)

---

## 1. Summary

![Status of the five verification and validation levels](../figures/validation/vv_status.png)

| Level | Question | Status | Main evidence |
|---|---|---|---|
| 1. Code verification | Does the code solve its equations correctly? | **done** | 15 checks against exact solutions, an independent code and hand calculations: 12 within 5 %, force balance within 3 %, drop-oscillation frequency within 10.5 % and approaching the exact value (two meshes); oscillation damping too weak (open); not covered: Drude k_e path, gas–metal exchange, pocket mass balance |
| 2. Solution verification | How large is the numerical error of the current runs? | **partial** | three-mesh study of the launch to 315 ps: momentum within 0.6 %, axis speed within 0.03 % (L2–L3). The tear (about 4 ns) is on one radial mesh only, with the wall about one cell thick at the tear. A run refined along the flight path (C) shows that the arrival time at the receiver is **not** mesh-converged (20.6 ns against 23.6–23.7 ns). A drop-impact test shows that the impact and the deposit are not resolved on the LIFT meshes, and that the peak wall pressure does not converge. 4 % of the laser energy is unaccounted for at 315 ps, 7 % at 2.16 ns |
| 3. Input validation | Are the material and laser inputs right for titanium? | **failed for 3 inputs in the reference case; 2 corrected approximately in the current case** | reference case: surface tension constant (9 % high at 2,500 K), electron–lattice coupling 5–27 times high above 5,000 K, electron heat capacity about 2 times high. Current case: coupling capped at the first-principles peak and heat capacity from the Sommerfeld fit (Hobmaier et al. 2026; not their full temperature dependence), surface tension at its melting-point value but still constant; the density gives the right film mass but no thermal expansion |
| 4. Sub-model validation | Do the physics sub-models behave as titanium and thin films do? | **partial** | heating, phase explosion, stress confinement and thin-film bulging compared with the literature: mechanisms consistent; two missing mechanisms identified (stress waves, phase explosion); no matched numbers |
| 5. System validation | Does the whole simulated LIFT event match an experiment? | **not done** | no public measurement under matching conditions; the predicted sequence (bulge, cup, rupture, droplet smaller than the spot) is reported in several experiments on other metals |

**Bottom line.** The equations that carry the result are verified against exact or independent solutions; the Drude conductivity path, the gas–metal exchange and the pocket mass balance are not covered by a test (see the code review, docs/CODE_REVIEW.md). Two defects found by the mesh study (fixes 8 and 9) had made the earlier reference result about 80 % too low in momentum. The current result is a mesh-converged solution of the launch to 315 ps, of a model that lacks two known mechanisms (stress waves, phase explosion) and runs far above the range of its evaporation closures. It is not validated. The tear and flight are mesh-limited.

---

## 2. Method

**Definitions.**
- **Verification:** the code solves its equations correctly (code verification), and the numerical error of a given run is known (solution verification).
- **Validation:** the equations describe the real process. It needs measurements, and it is quantified by comparing a simulated quantity S with a measured value D. The comparison error E = S − D is judged against the combined uncertainty u_val from numerics, inputs and experiment, as in the ASME V&V 20 standard. If |E| ≲ u_val, the model agrees within its uncertainty; otherwise the difference is a model error.

**The five levels.** Validation is built bottom-up: the inputs (level 3) and sub-models (level 4) are checked separately before the full system (level 5). A failure at a lower level explains, and must be fixed before, a mismatch at a higher one.

**Rules used in this report.**
1. A number is compared only with the same quantity under comparable conditions: material, film thickness, wavelength, pulse duration, fluence definition and gap.
2. Every literature value quoted was read in the source: in its abstract, its full text or an open-access copy. Papers whose abstract could not be read are listed as pending.
3. No figure from a publication is reproduced; published values are re-plotted from the equations given in the sources, with the source named.
4. Where something is an estimate, it says so.

**Intended use and the quantities to compare.** A model is not validated in general. A validation claim holds for one quantity, under stated conditions, to a stated uncertainty, for a stated use. The same model can pass on one quantity and fail on another. The quantities below are therefore fixed here, from the intended use, before any measurement is seen.

- **Intended use:** predict what a 71.4 nm titanium film on glass does under one 343 nm, 214 fs pulse at about 332 mJ/cm² (peak, before the glass): how fast the metal leaves the donor, and in what form.
- **Validation domain:** that film and pulse, at fluences around the operating point. A comparison far from it, such as a threshold, says little about the operating point.

| Quantity | Physics it tests | What the model can give today | Role |
|---|---|---|---|
| Film or jet front position and speed against time at about 332 mJ/cm², 0.3–2 ns (time-resolved imaging) | the vapour drive and the launch, at the operating point | 389.5 m/s near the axis at 315 ps, mesh-converged within about 1 % (§4); position to 2 ns on the coarse mesh. **Input uncertainty tens of percent** (§5.2): it depends on the 10,000 K closure cap (+43 % at 15,000 K), the evaporation coefficient (−30 % at 1.0) and the electron conductivity (−29 % at k_e0 × 2) | **primary** validation quantity, once those inputs are constrained independently |
| Melting threshold fluence | optics and two-temperature heating at moderate temperature, which every later stage depends on | F0 ≈ 15 mJ/cm² from the 1-D sweep (§6), biased low: no latent heat of melting, and the Drude conductivity lowers it by about 8 % | **check of the inputs** (level 4) |
| Diameter of the hole left in the donor | the tear of the dome wall | not yet: the tear depends on the radial cell size (§4) | secondary, after the tear is resolved (§10 step 5) |
| Transfer (launch) threshold fluence | the physics near the critical point | the model's launch begins at about 92 mJ/cm², where the surface passes 0.9 T_c (§6). There, real titanium undergoes phase explosion, which the model leaves out, and the evaporation closures reach their 10,000 K cap | **diagnostic only**: a mismatch would show the missing physics, which is already known to be missing. Agreement would not validate the operating point, and disagreement would not invalidate it |
| Arrival time, impact, deposit | flight and impact | not converged or not resolved (§4) | not compared until resolved |

Rules for using them:
1. **Fix the quantities, the conditions and the pass criterion (|E| ≲ u_val) before the data are seen.** Choosing afterwards the quantities that happen to agree is not validation.
2. **Compare several quantities that test different mechanisms.** One agreeing quantity can hide errors that cancel. Here the missing stress waves would add push, and the Drude conductivity makes the surface too hot, which also adds push; a matching launch speed could come from both errors together. Agreement on the front position, the melting threshold and, later, the hole diameter is much harder to get by accident.
3. **Report every comparison made, including the failed ones.**

---

## 3. Level 1: code verification

Each equation added to OpenFOAM was tested on its own, against an exact solution, an independent code or a hand calculation.

![Error of each verification test](../figures/validation/verification_errors.png)

*Magnitude of the error of each test against its exact or reference value, on a logarithmic scale. Solid bars: run with the released code. Pale bars: development runs of code paths (laser, evaporation, recoil, parallel decomposition) that the last two corrections to the interface transport did not touch. The dotted line marks 5 %.*

| # | Part | Test | Reference | Result | Verdict |
|---|---|---|---|---|---|
| 1 | Laser energy | energy deposited in a 1-D film | analytic | −0.2 % | ✅ |
| 2 | Laser radial profile | deposited power against r | exp(−2r²/w₀²) | largest deviation 0.02 % | ✅ |
| 3 | Two-temperature model | peak electron temperature, 1-D column | independent finite-difference code | 6636 K against 6672 K, −0.5 % | ✅ |
| 4 | Two-temperature model | time at which electrons and lattice meet | same | 0.500 ps against 0.496 ps, +0.8 % | ✅ |
| 5 | Evaporation | Hertz–Knudsen flux in every evaporating cell | formula | ratio 1.000000 | ✅ |
| 6 | Recoil | 0.54 p_sat in every recoil cell | formula | within 0.1 % | ✅ |
| 7 | Force on the film | logged force budget against the film's momentum change, mesh-study case with all fixes | Newton's second law | 0.969 (L2), 0.977 (L3) over 2–315 ps (earlier, reference run: 0.99, 0.96, 0.94 to 0.4 ns, recoil and vapour entries only) | ✅ (2–4 % unexplained) |
| 8 | Surface tension | static drop, 10 cells per radius | Laplace law, 16.40 MPa | −2.75 % | ✅ |
| 9 | Surface tension | static drop, 40 cells per radius | same | −4.09 % (−2.75, −3.80, −4.09 % at 10, 20, 40 cells: does not decrease under refinement) | ⚠️ known limit |
| 10 | Viscosity | decaying pipe flow | exact solution | −0.12 % | ✅ |
| 11 | Moving film | film moving at −170 m/s | velocity and pressure unchanged | velocity exact; pressure within 0.1 % | ✅ |
| 12 | Mass | metal volume of a static drop | constant | change below 10⁻⁶ | ✅ |
| 13 | Parallel runs | serial against 3 and 4 processes | identical | 8 digits | ✅ |
| 14 | Inertia + surface tension | drop oscillation frequency, 20 cells per radius | Lamb's solution | −10.5 %, approaching Lamb's value (−12.9 % at 10 cells; two meshes only) | ⚠️ |
| 15 | Inertia + surface tension + viscosity | drop oscillation damping | Lamb's solution | 70 % too low, not converging | ❌ open |

![Static drop](../figures/verification/static_drop.png)

*Static drop: error of the pressure jump against the Laplace law (left) and largest spurious velocity (right) at 10, 20 and 40 cells per drop radius.*

![Drop oscillation](../figures/verification/oscillating_drop.png)

*Oscillating drop at two resolutions against Lamb's damped oscillation. The frequency approaches the exact value as the mesh is refined; the damping is too weak.*

![Two-temperature model against the independent code](../figures/verification/ttm_column_vs_fd.png)

*Two-temperature model in a 1-D film against the independent finite-difference code `tools/ttm_fd_1d.py`.*

**Comparison with other solvers of the same type.** The surface-tension behaviour (an error that does not decrease under refinement, spurious velocities that do not decay, weak damping) is a known property of the continuum-surface-force method with curvature from the gradient of α. Deshpande et al. (2012) report that in interFoam the curvature converges to a value about 10 % off the exact one. Lippert et al. (2022), comparing several open-source and commercial volume-of-fluid solvers, conclude that the surface-tension approximation of the OpenFOAM solvers needs significant improvement. This solver's static-drop error (2.75–4.1 %) is within that range.

**Defects found and corrected by the tests:** 15, listed in [VERIFICATION.md §4](VERIFICATION.md#4-defects-found-and-corrected). Among them:
- the recoil was applied at half strength;
- a false film edge at the outer boundary pushed on the film;
- the interface compression had no effect on a moving interface;
- a moving interface carried a false pressure of −ρU².

**Verdict, level 1: done.** The code solves its equations correctly. One open point remains, the damping of interface oscillations, which matters for the thinning of liquid walls.

---

## 4. Level 2: solution verification

**What has been done.**
- **Mesh study of the current case** ([VERIFICATION.md §2.4](VERIFICATION.md#24-solution-verification-of-the-mesh-study-case)): three meshes (62,010 / 124,200 / 248,252 cells, ratio √2) to 315 ps. Film momentum 9.116 / 9.104 / 9.061 × 10⁻¹³ kg m/s (spread 0.6 %, no order can be given because the change grows on the finer pair); speed within 1 µm of the axis 396.3 / 389.6 / 389.5 m/s (converged); film thickness on the axis GCI 0.02 %. Before fix 8 the momentum differed by about 6 % per level.
- **Time step:** L2 at three largest time steps (0.595, 1.0, 1.68 ps) gave the momentum within 0.4 % (GCI 0.2 %), so the time-step error is small against the mesh error.
- **Energy and mass balance** (L1): laser deposition −0.06 %; 4.0 % of the laser energy not accounted for at 315 ps and 7.1 % at 2.16 ns, attributed (not proven) to the mismatch between the temperature and α transports.
- **Resolution from scale analysis** (reference case) ([MODEL.md §8–9](MODEL.md#8-characteristic-scales-and-dimensionless-numbers)):
  - 16 cells across the 71.4 nm film (4.46 nm), resolving the 9.7 nm absorption depth with about two cells per depth (the deposition is exact per cell, [MODEL.md §3.2](MODEL.md#32-implementation));
  - 6 nm cells for the first 3 µm below the film, so the dome tip stays sharp; on coarser cells it smeared to α ≈ 0.5.
- **Time step** set by the flow and interface Courant numbers (`maxCo`, `maxAlphaCo`) and the staged `maxDeltaT`, which keeps it below the capillary limit of about 4.4 ps on the film cells. `maxThermalCourant` is not a time-step limit (it bounds the gas–metal exchange).
- **Conservation:** the metal volume is conserved by the transport apart from evaporation: the film of the current case lost 0.098 % of its volume over 0–315 ps.
- **Flight on a second mesh (run C)** ([RESULTS.md §2](RESULTS.md#2-runs-in-progress)): 15 nm instead of 71 nm vertical cells along the flight path, from 2.96 to 34.82 ns. The bulk of the jet flies within 3 % of run A's speed, but a thin thread at the tip reaches the receiver 3 ns earlier (20.6 against 23.6–23.7 ns, at about 650 instead of about 510 m/s). The arrival time and the impact speed are therefore not mesh-converged.
- **Drop impact on a wall** ([VERIFICATION.md §2.5](VERIFICATION.md#25-drop-impact-on-a-rigid-wall)): a drop of the jet's size and speed (0.22 µm, 495 m/s) on a rigid wall at 20, 40 and 80 cells per diameter, and on the cells of the LIFT meshes.
  - The largest spread is mesh-converged (β_max ≈ 2.49), but 10–34 % above published correlations.
  - The peak wall pressure rises with every refinement (0.37 to 3.0 GPa), so no impact pressure from this model is converged.
  - On the 49 × 71 nm cells of L1 the drop is pressed into the wall cell layer and smeared below α = 0.5; the metal is conserved but drawn nowhere.

**What has not been done.**
1. **The tear and the jet are on one radial mesh.** On L1 and C the dome wall is about one radial cell (49 nm) thick when it breaks at about 4 ns, and from about 7 ns the jet is only 2–3 radial cells wide. A radially refined run of the tear (about 10–15 nm for r < 3.5 µm, from about 3 ns) has not been started; until it has, the arrival time and the impact speed cannot be called converged.
2. **The deposit is not resolved.** The drop-impact test shows that about 5 nm cells near the wall (40 per jet diameter) are needed; the LIFT meshes have 49 × 71 nm (L1) and 49 × 15 nm (C).
3. **The film is still accelerating at 315 ps** (433 m/s at 1.9 ns on L1), so the mesh study covers the early launch, not the final launch speed.
4. **The energy residual** has not been computed on L2 and L3.

**Verdict, level 2: partial.**

---

## 5. Level 3: input validation

Every titanium input was compared with measured or first-principles values where a source could be read.

![Model inputs against published values for titanium](../figures/validation/input_validation.png)

*(a) Density: the model's constant against the measured density of pure liquid titanium (Ozawa et al., 2017; measured 1640–2090 K, extrapolated beyond) and of the alloy Ti-6Al-4V (Li et al., 2006). (b) Surface tension: the model's constant against measurements on pure liquid titanium (Seimiya et al., 2022). (c) Electron–lattice coupling: the model's table against the published peak for titanium (Hobmaier et al., 2026; Lin et al., 2008 as reported by Hobmaier). (d) Electron heat capacity: the model against the first-principles result (Hobmaier et al., 2026).*

### 5.1 Comparison

| Input | Model | Published | Source | Difference | Verdict |
|---|---|---|---|---|---|
| Liquid density | 4515 kg/m³, constant (within 0.2 % of the room-temperature solid value, 4,506 kg/m³) | ρ = 4193 − 0.2376 (T − 1941 K) kg/m³ for pure liquid Ti, 1640–2090 K, expanded uncertainty ±1.4 % | Ozawa et al. 2017 (read in the open PDF) | 7.7 % above the liquid at the melting point. With the deposited 71.4 nm the mass per area ρh is right (solid Ti at 300 K: 4,506 kg/m³, +0.2 %); what is missing is the expansion of the liquid film (7.5 % thicker at the melting point) | ⚠️ |
| Liquid density (alloy, for comparison) | – | ρ = 4123 − 0.254 (T − 1943 K) kg/m³ for Ti-6Al-4V | Li et al. 2006 (abstract) | supports the pure-Ti value | – |
| Surface tension | 1.64 N/m, constant | σ = 1.613 − 0.000205 (T − 1941 K) N/m for 99.98 % pure liquid Ti, free of oxygen contamination | Seimiya et al. 2022 (abstract) | +1.7 % at the melting point; +9 % at 2,500 K; +17 % at 3,000 K. No temperature dependence in the model, so no Marangoni flow | ❌ |
| Electron–lattice coupling G | table from 10¹⁸ (300 K) to 10²⁰ W/(m³ K) (20,000 K) | peak ≈ 2.5×10¹⁸ W/(m³ K) (first principles); Lin et al. about 1.5 times higher | Hobmaier et al. 2026 (full text) | 5–8 times at 5,000 K; 14–20 times at 10,000 K; 27–40 times at 20,000 K | ❌ |
| Electron heat capacity | 630 T_e J/(m³ K) | Sommerfeld fit 318 T_e; full curve peaks at 2.29 MJ/(m³ K) near 12,000 K | Hobmaier et al. 2026 (full text) | about 2 times; 3.3 times at 12,000 K | ❌ |
| Electron conductivity form | Drude, 18.9 T_e/T_l W/(m K) | the Drude form overestimates the peak lattice temperature of Ti by 7 % (melting threshold), up to 19 % | Hobmaier et al. 2026 (full text) | known bias, same direction as the two rows above | ⚠️ |
| Critical temperature | 9,500 K (used only by a switched-off sub-model) | 8,980 K | as cited by Hobmaier et al. 2026 | 6 %, no effect on results | ⚠️ |
| Recoil coefficient | 0.54 p_sat | 0.54 p_sat for strong evaporation into vacuum; Knudsen-layer jump conditions | Anisimov 1968; Knight 1979 (abstract) | consistent; back pressure of the trapped vapour handled separately | ✅ |
| Optical constants at 343 nm | n = 1.7283, k = 2.8242 → R = 0.428, depth 9.66 nm | n, k of Ti at room temperature, tabulated by Johnson & Christy (1974): 1.72, 2.82 at 0.342 µm and 1.82, 2.87 at 0.354 µm (`tools/optics/Ti_Johnson_Christy_1974.csv`) | tabulated data read through refractiveindex.info (the paper itself not read) | linear interpolation to 343 nm, f = (0.343 − 0.342)/(0.354 − 0.342) = 0.0833, gives n = 1.7283, k = 2.8242: **the case's values exactly**; R = ((n − 1.5463)² + k²)/((n + 1.5463)² + k²) = 0.42831 and α = 4πk/λ = 1.03469e8 1/m (`tools/optics/ti_optics.py`, `tests/test_ti_optics.py`). Remaining uncertainty: the glass index 1.5463 is not sourced (±0.09 changes the absorbed fraction 1 − R by −2.8 % / +1.6 %), and the constants are for room temperature, while during the pulse the electrons reach about 20,000 K, which the model does not represent [size not estimated] | ✅ room-temperature values; ⚠️ glass index, hot-electron optics |
| Liquid viscosity | 2.35 mPa s | measured for molten Ti by oscillating drop | Ishikawa et al. 2012 (value in the full text, not read) | not checked | pending |
| Vapour pressure | Clausius–Clapeyron from 1 atm at 3,560 K, h_v = 9.1 MJ/kg | vapour-pressure equations for the metallic elements | Alcock et al. 1984 (abstract not available) | not checked | pending |
| Evaporation coefficient | β = 0.18 | none read | – | not checked | pending |

### 5.2 How much do the input errors matter?

**Density and surface tension.** In an incompressible model the density enters the launch through the mass per area ρh of the film. That mass is set by the deposited film, 71.4 nm of solid titanium at 4,506 kg/m³ at room temperature, and the case's 4,515 kg/m³ reproduces it to 0.2 %. Using the measured liquid density with the same thickness would remove 7 % of the metal, so it is not a correction. What the model misses is that the liquid expands: with the same mass, the film at the melting point is 7.5 % thicker (4,506 / 4,193), and more at higher temperature. A first-order scaling estimate with the mass held fixed, not a rerun:

![First-order effect of the measured density and surface tension](../figures/validation/input_effect_estimate.png)

*Change of four quantities if the film expanded as the measured liquid density requires (mass per area fixed) and the surface tension followed the measured σ(T), at three metal temperatures. The launch acceleration p/(ρh) for the same vapour pressure does not change (+0.2 %, the difference between 4,515 and 4,506 kg/m³). The Weber number rises by 2–17 % and the speed at which a torn sheet retracts falls by 1–8 %, both through the lower surface tension. The capillary time grows by 9–24 %, mostly because the expanded film is thicker.*

So neither input error changes the launch speed to first order. Both matter for the capillary stage (rupture and droplet formation): the hot liquid has a lower surface tension and a thicker film than the model. An earlier version of this section stated that the measured density would raise the launch acceleration by 8–15 %; that estimate wrongly changed the density at a fixed thickness, which removes metal.

**Coupling and electron heat capacity.** A 1-D sensitivity study with the solver's own two-temperature equations ([LITERATURE.md §3.3](LITERATURE.md#33-does-it-matter-a-sensitivity-study)):

![Sensitivity of the surface temperature to the two-temperature parameters](../figures/literature/ttm_parameter_sensitivity.png)

*Temperatures at the glass-side surface for the reference parameters (A), the coupling capped at the level of Lin et al. (B), and the first-principles values of Hobmaier et al. (C).*

| Glass-side surface | A: reference | B: Lin level | C: first principles |
|---|---|---|---|
| Peak lattice temperature | 18,600 K at 0.28 ps | 16,500 K at 2.35 ps | 20,200 K at 2.88 ps |
| Electrons and lattice meet | 0.25 ps | 1.73 ps | 2.28 ps |
| Lattice temperature at 20 ps | 13,500 K | 13,400 K | 15,900 K |

The coupling error mainly changes how fast the lattice heats (0.25 ps instead of about 2 ps). The peak surface temperature changes by only −11 % to +9 %. Because the model evaluates the vapour pressure with the temperature capped at 10,000 K, and the surface stays above that cap for the first 20 ps in all three cases, the early vapour drive is nearly unchanged. With first-principles values, the surface stays hotter for longer, so the vapour drive would probably last longer.

**Sensitivity of the launch at the operating fluence** (1-D column at the beam centre, 332 mJ/cm², one input changed at a time, run to 1 ns; [figure](../figures/validation/sensitivity_332mJ.png), data in [`figures/validation/data/sensitivity/`](../figures/validation/data/sensitivity/), [INVESTIGATION_LOG.md §19](INVESTIGATION_LOG.md#19-sensitivity-of-the-launch-to-the-uncertain-inputs-30-nov)). Base: 486 m/s at 997 ps (439 m/s at 302 ps).

| Input changed | Film speed at about 1 ns, against the base |
|---|---|
| cap of the evaporation closures 10,000 → 15,000 K / 30,000 K / 8,980 K (T_c) | **+43 % / +52 % / −17 %** |
| evaporation coefficient 0.18 → 1.0 / 0.36 / 0.09 | **−30 %** / +1 % / −13 % |
| Drude k_e0 × 2 | **−29 %** |
| fluence ±10 % (stands for the optics and the fluence calibration) | +16 % / −16 % |
| initial pocket gap 1 nm → 10 nm / 3 nm / 0.3 nm | −16 % / −2 % / −0.2 % |
| G capped at 3.7e18 instead of 2.5e18 (Lin et al. level) | −0.5 % |
| C_e capped at its first-principles peak, 2.29 MJ/(m³ K) | +0.4 % (the peak surface temperature rises from 20,100 to 23,700 K) |
| critical endpoint (`saturationModel criticalEndpoint`, T_c = 8,980 K) with p_c = 0.36 / 0.72 / 1.44 GPa | **−44.5 % / −16.5 % / +15.6 %** (269.5 / 405.5 / 561.6 m/s) |

The speed depends on the inputs that control how much of the surface is held at the closure cap, and for how long. It hardly depends on the inputs that control how hot the surface gets above the cap, because the closures do not see temperatures above it. The cap has no physical basis: above the critical temperature (8,980 K) a saturation pressure does not exist. The k_e0 × 2 variant is only a crude stand-in for the first-principles conductivity, and the evaporation coefficient's effect is not monotonic, for reasons not yet established.

**Critical endpoint (gate G1 of the near-critical plan).** Ending the saturation curve at the critical point removes the arbitrary 10,000 K cap: all closures are evaluated at min(T, T_c), and p = p_c above T_c. With p_c = p_CC(T_c) = 0.719 GPa the result equals the cap at T_c (405.5 against 405.6 m/s), as it must, since it is the same closure. But p_c of titanium is not sourced, and over the bracket 0.36–1.44 GPa the launch speed ranges from 269.5 to 561.6 m/s: (561.6 − 269.5)/485.7 = 60 % of the base. It scales roughly as √p_c (269.5/405.5 = 0.665 for p_c × 0.5, 561.6/405.5 = 1.385 for p_c × 2). **The arbitrary cap is replaced by a physical parameter, but the uncertainty is not reduced until p_c is sourced** (§10, blocking).

**What follows.** The launch speed, the primary validation quantity (§2), is mesh-converged within about 1 %, but its input uncertainty is tens of percent and is set by the cap, the evaporation coefficient and the electron conductivity. So u_input dominates u_val. There are also enough adjustable inputs that a measured speed could be matched by tuning them (rule 2 of §2). A comparison of the launch speed with an experiment is therefore only meaningful once those three inputs are constrained independently, or the cap is replaced by a physical model of the near-critical state.

**Combined.** The density does not bias the launch speed. With first-principles two-temperature parameters the surface stays hotter for longer, so the vapour drive would probably last longer. The 2-D case with corrected inputs, `cases/fsLIFT_332mJ_Ti_meshStudy`, gives about 390 m/s at 315 ps against 191.7 m/s at its peak for the reference run, but it also contains fixes 1–9 of the code review and a different radial mesh, so the share of the inputs in that difference has not been separated.

**Verdict, level 3: failed for three inputs in the reference case** (temperature dependence of the surface tension, electron–lattice coupling, electron heat capacity); the density gives the right film mass but no expansion. The current case uses the first-principles level of the coupling and the Sommerfeld heat capacity, and the melting-point surface tension; the temperature dependences of all three are still missing.

---

## 6. Level 4: sub-model validation

The sub-models are checked against what is known for titanium and for femtosecond irradiation of thin metal films. Where the conditions differ, the comparison is about mechanisms, not numbers.

| Sub-model | Model behaviour | Literature | Assessment |
|---|---|---|---|
| Heating of electrons and lattice | reference case: electrons peak about 16,400 K at 0.54 ps, lattice equal by 0.6 ps. Current case (first-principles level inputs): electrons up to 25,000–27,000 K, lattice about 20,000 K at about 3 ps | first-principles titanium parameters give equilibration in about 2 ps (Hobmaier et al., 2026) | reference case too fast; current case consistent with the 1-D first-principles case C (§5.2) |
| Heat confinement | energy stays near the glass-side surface for nanoseconds | consistent with the low equilibrium electron conductivity of Ti | consistent |
| Phase explosion | sub-model switched off; surface reaches about 20,000 K (16,400 K in the reference case) | onset taken at 0.9 T_crit ≈ 8,100 K (Hobmaier et al., 2026) | **missing mechanism**: the surface is about 2.5 times the onset temperature |
| Stress waves and spallation | none (incompressible metal) | stress confinement when heating is faster than the acoustic time; liquid Ti sound speed 4.4 km/s (Hobmaier et al., 2026). Spallation of a titanium film by a stress wave is found in a combined two-temperature and molecular-dynamics simulation (Wang et al., 2021, which has a published correction). Spallation of 300 nm nickel films irradiated through the glass substrate (Temnov et al., 2020) | **missing mechanism**: the acoustic time across the film (16 ps) is far longer than the heating (0.3 ps), so the real film is stress-confined |
| Vapour-driven push | trapped vapour at the glass-side surface pushes the film | the back of the film reaches boiling before the film melts through, so the transfer is vapour-driven (Adrian et al., 1987, nanosecond pulses) | consistent |
| Bulging of a thin film | the heated centre bulges into a dome; its wall breaks and the central cap flies free | single ultrafast pulses on a 40 nm gold film give bump deformation, then bump rupture, then ablation as the fluence rises (Zhou & Shen, 2026); microbumps and nanojets on Cu and Cu/Ag films shaped by electron–lattice non-equilibrium (Naghilou et al., 2019); nanobumps on gold films in femtosecond LIFT (Tseng et al., 2012); modelled melt hydrodynamics in noble-metal films (Wang, Kuchmizhak et al., 2017) | consistent mechanism |
| Femtosecond ablation of thin titanium films | – | single- and multi-pulse ablation regimes of thin Ti films at 515 and 1030 nm (Kuzmin & Klekovkin, 2022) | numbers not compared: the full text could not be read (publisher site unavailable, abstract only through literature search), and the abstract gives no threshold. The experiment is probably front-side ablation at 515 and 1030 nm [not confirmed], unlike this case |
| Response of the film to fluence (model only, §10 step 2) | 1-D sweep at this case's conditions, 10–500 mJ/cm² before the glass ([figure](../figures/validation/threshold_sweep.png), [INVESTIGATION_LOG.md §18](INVESTIGATION_LOG.md#18-fluence-sweep-with-the-solver-the-threshold-test-30-nov)): the glass-side surface reaches 1941 K at F0 ≈ 15 mJ/cm², 3560 K at ≈ 32 mJ/cm², and 0.9 T_c = 8,082 K at ≈ 92 mJ/cm². The film barely moves below about 100 mJ/cm² (10 m/s at 100, 0.1 m/s at 50); a straight line through the speeds at 160–500 mJ/cm² reaches zero at 92 mJ/cm² | no measurement to compare with | **not validated.** The launch becomes appreciable exactly where the surface passes 0.9 T_c, where real titanium would undergo phase explosion, which the model leaves out; the launch threshold is therefore set in the range where the model's physics is least complete. The melting threshold is biased low: no latent heat of melting, and the Drude conductivity lowers F_th by about 8 % (Hobmaier et al., 2026) |

![Section and 3-D view at 6.0 ns on the coarse mesh](../figures/fsLIFT_332mJ_Ti_meshStudy/flight_L1_6.0ns.png)

*The current simulated sequence (coarse mesh L1): launch as a plug (to 0.3 ns), dome (to about 4 ns), break of the dome wall (3.96–4.26 ns) and a central cap in flight (6 ns shown). The superseded reference run showed the same sequence about three times slower (wall rupture at 13.4 ns). This is the sequence the thin-film studies above describe qualitatively.*

**Verdict, level 4: partial.** The heating, heat confinement, vapour drive and film bulging are consistent with the literature. Two mechanisms that the literature shows to be active under these conditions are missing: stress-wave spallation and phase explosion.

---

## 7. Level 5: system validation

**Status: not done.** No public measurement exists under the conditions of the reference case: a 71.4 nm titanium film on glass, 343 nm, 214 fs, 332 mJ/cm² before the glass, and a 12 µm gap.

**What the result predicts**, for comparison with a future experiment at matching conditions:

| Observable | Simulated | Reliability |
|---|---|---|
| Speed of the film centre at 315 ps | 389.5 m/s (finest mesh) | mesh-converged (0.03 %) |
| Film displacement on the axis at 1 / 4.9 ns | 0.44 / 2.41 µm | coarse mesh |
| Highest speed on the axis | 432.9 m/s at 1.9 ns | coarse mesh; 1.7 % above the finest mesh at 315 ps |
| Break of the dome wall | 3.96–4.26 ns | mesh-limited (wall about one cell thick) |
| Central cap in flight | about 410–420 m/s at 5–6.5 ns, 62–68 nm thick | coarse mesh; not resolved after about 7 ns |
| Arrival of the jet tip at the receiver (12 µm gap) | 23.6–23.7 ns at about 495 m/s (L1); 20.6 ns at about 650 m/s (C) | **not mesh-converged**: a thread two radial cells wide; the bulk of the jet flies within 3 % on both meshes |
| Peak pressure on a rigid receiver | 508 MPa (L1) | **not mesh-converged** ([VERIFICATION.md §2.5](VERIFICATION.md#25-drop-impact-on-a-rigid-wall)); the model's metal is incompressible |
| Deposit on the receiver | a film thinner than one cell, r = 1.7 µm at 30 ns (L1, rigid receiver) | **not resolved** ([VERIFICATION.md §2.5](VERIFICATION.md#25-drop-impact-on-a-rigid-wall)); no solidification model |
| Transfer regime | a central cap drawn into a jet about 0.2 µm across, with ring fragments | qualitative; the jet is 2–3 cells wide and the fragments are below the cell size |

![Speed, momentum and position of the metal on the coarse mesh](../figures/fsLIFT_332mJ_Ti_meshStudy/flight_L1_history.png)

**Qualitative comparison with experiments on other metals.** The predicted sequence agrees with what is observed in LIFT of metal films:
- the donor film bulges outward from the centre of the laser spot before material leaves (Willis & Grosu, 2005, Al and Ni);
- the transferred droplets are much smaller than the laser spot (Willis & Grosu, 2005). In the superseded reference run the droplet's equal-volume diameter (0.79 µm) was about a quarter of the beam's 1/e² radius (3 µm); the volume of the cap in the current run has not yet been measured;
- liquid-metal droplets are ejected and deposited from pure copper and gold films (Visser et al., 2015);
- femtosecond LIFT of thin metal films produces dots, droplets and nanobumps whose size depends on fluence and film thickness (Tseng et al., 2012; Grant-Jacob et al., 2013; Han et al., 2022).

This is corroboration of the mechanism, not validation: the metals, pulse durations, film thicknesses and fluences differ, and no number is compared.

**Verdict, level 5: not done.**

---

## 8. Literature evidence base

| Collection | Papers | Status |
|---|---|---|
| Register of related papers ([`literature/register.csv`](../literature/register.csv)) | 62 | 57 confirmed against their DOI or exact title; 11 full texts read |
| Further papers screened for this report ([`literature/screened_candidates.csv`](../literature/screened_candidates.csv)) | 48 | abstract read and judged relevant; each with its level and the reason |
| Relevant papers whose abstract could not be read | 8 | pending (listed in the same file) |
| **Total identified** | **118** | |

Of the 48 screened papers: 6 provide input data (level 3), 14 concern femtosecond irradiation of thin films (level 4), 16 concern LIFT itself (level 5), and 12 the numerical and evaporation methods. About 640 search records were screened to find them (Scite, Crossref, arXiv). The search is not exhaustive.

**Matched-condition validation sources in the public literature: none found.** The closest are:
- femtosecond ablation of thin titanium films (Kuzmin & Klekovkin, 2022);
- blister-based transfer from a titanium film on glass with femtosecond pulses (Goodfriend et al., 2024);
- LIFT of titanium films with nanosecond pulses (Zhao & Hu, 2019; Zhao et al., 2018).

---

## 9. What can and cannot be claimed

**Can be claimed:**
- The equations that carry the result reproduce exact solutions, an independent code or hand calculations, with the exceptions stated. Not covered by a test: the Drude conductivity path, the gas–metal exchange (inactive) and the mass balance of the trapped-vapour pocket.
- The launch of the current case to 315 ps is a verified, mesh-converged solution of the stated model (momentum within 0.6 %, axis speed within 0.03 %), with 4 % of the laser energy unaccounted for.
- The predicted mechanism (bulge, dome, rupture of the dome wall, a central piece in flight smaller than the spot) is consistent with experiments on metal films.
- Four titanium inputs of the reference case differ from measured or first-principles values, and their effect has been estimated; two are corrected approximately in the current case.

**Cannot be claimed:**
- That the model is validated.
- That the launch speed, separation time or droplet size are predictions of an experiment.
- That the time of the tear, the speed and shape of the cap after about 7 ns, the fragments, the arrival time at the receiver, the impact speed or the impact pressure are mesh-converged.
- Any shape or size of the deposit.
- That agreement with a measured transfer threshold would validate the launch at the operating fluence, or that disagreement would invalidate it. The model's launch onset lies where its phase-explosion physics is missing (§2, §6).
- Any number of the superseded reference run (191.7 m/s, separation at 13 ns, 0.254 µm³ droplet).

---

## 10. Validation plan

Validation compares a simulated quantity with a measured one, E = S − D, and judges |E| against u_val = √(u_num² + u_input² + u_D²) (§2). Two facts set the order:
- **Only the early launch is fit for comparison.** The film speed near the axis at 315 ps (389.5 m/s) is mesh-converged within about 1 %. The tear, the arrival time, the impact and the deposit are mesh-limited (§4), so a mismatch there could be numerical.
- **The model lacks two mechanisms active at these conditions**, stress waves and phase explosion (§6). A system-level mismatch is therefore likely, and the lower levels must be checked first, so that a mismatch can be traced.

The steps run from the cheapest, which tests the inputs every later step depends on, to the only true validation.

0. **Blocking: source the critical pressure of titanium.** With the critical-endpoint closure (`saturationModel criticalEndpoint`) the launch speed at the operating fluence varies by 60 % of its base value over p_c = 0.36–1.44 GPa (§5.2), roughly as √p_c. No comparison of the launch speed with an experiment means anything until p_c is known to better than about ±20 % [the source and its uncertainty are not yet known].
1. **Constrain the inputs the launch depends on** (§5.2 sensitivity sweep). In order of their effect on the launch speed at the operating fluence:
   - the 10,000 K cap of the evaporation closures, which has no physical basis above T_c; replace it with a model of the near-critical state (phase explosion, or an equation of state; see step 6);
   - the evaporation coefficient (0.18, unsourced);
   - the electron heat conductivity at high T_e (first-principles k_e, Hobmaier et al., 2026);
   - the absorbed fluence (optical constants of Ti at 343 nm, unchecked).

   The coupling G and the heat capacity C_e change the launch speed by less than 1 % in that sweep, so their full temperature dependence is lower priority.

   **Also correct the remaining inputs.** Use the measured σ(T) and, with the deposited mass fixed, the expansion of the liquid film (Ozawa et al., 2017; Seimiya et al., 2022), and the full temperature dependence of G(T_e) and C_e(T_e) (Hobmaier et al., 2026). Check the pending inputs (viscosity, optical constants, vapour pressure) against their sources. Rerun the launch to 1 ns.
2. **Threshold test on titanium (sub-model validation, level 4). Tool built, first sweep done, no measurement yet.** Simulate single-pulse femtosecond irradiation of a thin titanium film at several fluences and compare with a published experiment (§2, quantities). **The melting threshold is the validation quantity:** it tests the optics and the two-temperature heating, which every later stage depends on. **A removal or launch threshold is a diagnostic only:** in this model it lies where the surface passes 0.9 T_c, in the range of the missing phase explosion. The test needs no new physics and runs in 1-D (`tools/benchmarks/make_threshold.sh`, `run_threshold.sh`, `threshold_analyze.py`, `plot_threshold.py`; a run takes about 75 s).
   - **Done:** a sweep at this case's own conditions (§6). These are predictions for step 4, not a validation.
   - **Needed:** the full text of a threshold experiment. The intended source (Kuzmin & Klekovkin, 2022) could not be read here. The test must then be rerun with that experiment's wavelength, pulse length, film thickness and optical constants. If the film is irradiated from the air side, the 1-D column also needs the substrate on the far side of the film, with the trapped-vapour pocket off.
3. **Proxy validation on a measured LIFT case (level 5, other metal).** Rerun the solver with the metal, film, pulse and gap of a published femtosecond or picosecond LIFT experiment that reports the front speed against time, the transfer threshold or droplet sizes, with uncertainties. Gold is the best first choice, because its two-temperature parameters and liquid properties are well established. The candidate papers (§8; [LITERATURE.md §8](LITERATURE.md#8-lift-experiments-not-yet-compared)) must first be read in full, which automated access could not do. The solver only warns outside pulse widths of 0.1 fs to 10 ps, but it has only been exercised with femtosecond pulses; a nanosecond experiment needs new settings and tests.
4. **System validation at the conditions of this case** (71.4 nm Ti on glass, 343 nm, 214 fs, 332 mJ/cm² before the glass, 12 µm gap). The quantities and their roles are fixed in §2:
   - **primary: film or jet front position and speed against time at the operating fluence, 0.3–2 ns**, by time-resolved imaging. Simulated: 389.5 m/s near the axis at 315 ps (mesh-converged); 0.44 µm at 1 ns (coarse mesh). Whether the imaging can resolve sub-micrometre motion in the first nanoseconds to the needed accuracy depends on the set-up [not checked];
   - **input check: the melting threshold** on the same film, if step 2 has no matching experiment;
   - **secondary, after step 5: the diameter of the hole left in the donor**;
   - **diagnostic only: the transfer threshold fluence.** In this model it falls where phase explosion is missing (§6), so it tests the missing physics, not the operating point;
   - **not compared until step 5: the deposited volume and shape.**

   The fluence must be given the same way in the experiment and the simulation: the peak fluence F₀ before the glass, and the 1/e² radius.
5. **Resolve the later stages before comparing them:** the tear on about 10–15 nm radial cells from about 3 ns; the impact on about 5 nm cells near the wall (§4); a solidification model for the deposit.
6. **Missing physics**, if the comparison requires it: a compressible metal with an equation of state, for stress waves and spallation (the approach of Zhao & Shin, 2012), and a phase-explosion description.

---

## 11. References

Only sources whose abstract or text was read are cited; the full screened list with DOIs is in [`literature/screened_candidates.csv`](../literature/screened_candidates.csv).

- Adrian, F. J., Bohandy, J., Kim, B. F., Jette, A. N., & Thompson, P. (1987). A study of the mechanism of metal deposition by the laser-induced forward transfer process. *Journal of Vacuum Science & Technology B, 5*(5), 1490–1494. https://doi.org/10.1116/1.583661
- Anisimov, S. I. (1968). Vaporization of metal absorbing laser radiation. *Soviet Physics JETP, 27*, 182–183.
- Deshpande, S. S., Anumolu, L., & Trujillo, M. F. (2012). Evaluating the performance of the two-phase flow solver interFoam. *Computational Science & Discovery, 5*, 014016. https://doi.org/10.1088/1749-4699/5/1/014016
- Goodfriend, N. T., et al. (2024). Laser-induced gas-phase transfer and direct stamping of nanomaterials: Comparison of nanosecond and femtosecond pulses. *arXiv:2412.09725*.
- Grant-Jacob, J. A., et al. (2013). Micron-scale copper wires printed using femtosecond laser-induced forward transfer with automated donor replenishment. *Optical Materials Express, 3*(6), 747. https://doi.org/10.1364/ome.3.000747
- Han, M., et al. (2022). Microparticles of high entropy alloys made by laser-induced forward transfer. *Materials, 15*(22), 8063. https://doi.org/10.3390/ma15228063
- Hobmaier, K., Allemand, G. E., Marmodoro, A., Verstraete, M. J., Minár, J., Huber, H. P., & Redka, D. (2026). First-principles electronic transport properties of Ti and Ti-6Al-4V for modeling ultrashort-pulse laser ablation. *Physical Review Materials*. https://doi.org/10.1103/6sn3-ltl4
- Knight, C. J. (1979). Theoretical modeling of rapid surface vaporization with back pressure. *AIAA Journal, 17*(5), 519–523. https://doi.org/10.2514/3.61164
- Kuzmin, E. V., & Klekovkin, A. V. (2022). Features of structuring and ablation of thin titanium films by femtosecond laser pulses. *Optics and Spectroscopy, 130*(4), 412. https://doi.org/10.21883/eos.2022.04.53727.66-21
- Li, J. J. Z., Johnson, W. L., & Rhim, W.-K. (2006). Thermal expansion of liquid Ti–6Al–4V measured by electrostatic levitation. *Applied Physics Letters, 89*, 111913. https://doi.org/10.1063/1.2349840
- Lin, Z., Zhigilei, L. V., & Celli, V. (2008). Electron-phonon coupling and electron heat capacity of metals under conditions of strong electron-phonon nonequilibrium. *Physical Review B, 77*, 075133. https://doi.org/10.1103/PhysRevB.77.075133 (values as reported by Hobmaier et al.)
- Lippert, A., Tolle, T., Dörr, A., & Marić, T. (2022). A benchmark for surface-tension-driven incompressible two-phase flows. *arXiv:2212.02904*.
- Naghilou, A., He, M., Schubert, J. S., Zhigilei, L. V., & Kautek, W. (2019). Femtosecond laser generation of microbumps and nanojets on single and bilayer Cu/Ag thin films. *Physical Chemistry Chemical Physics, 21*(22), 11846–11860. https://doi.org/10.1039/c9cp02174d
- Ozawa, S., Kudo, Y., & Kuribayashi, K. (2017). Precise density measurement of liquid titanium by electrostatic levitator. *Materials Transactions, 58*(12), 1664–1669. https://doi.org/10.2320/matertrans.l-m2017835
- Roache, P. J. (1994). Perspective: A method for uniform reporting of grid refinement studies. *Journal of Fluids Engineering, 116*(3), 405–413. https://doi.org/10.1115/1.2910291
- Seimiya, Y., et al. (2022). Round-robin measurement of surface tension for liquid titanium by electromagnetic levitation (EML) and electrostatic levitation (ESL). *Metals, 12*(7), 1129. https://doi.org/10.3390/met12071129
- Temnov, V. V., et al. (2020). Nondestructive femtosecond laser lithography of Ni nanocavities by controlled thermo-mechanical spallation at the nanoscale. *arXiv:2006.11661*.
- Tseng, M. L., et al. (2012). Fabrication of plasmonic devices using femtosecond laser-induced forward transfer technique. *Nanotechnology, 23*(44), 444013. https://doi.org/10.1088/0957-4484/23/44/444013
- Visser, C. W., Pohl, R., Sun, C., Römer, G.-W., Huis in ‘t Veld, B., & Lohse, D. (2015). Toward 3D printing of pure metals by laser-induced forward transfer. *Advanced Materials, 27*, 4087–4092. https://doi.org/10.1002/adma.201501058
- Wang, X., Ye, X., Yao, H., Wei, P., Yin, F., & Cong, J. (2021). Simulation of femtosecond laser ablation and spallation of titanium film based on two-temperature model and molecular dynamics. *Journal of Laser Applications, 33*(1), 012047. https://doi.org/10.2351/7.0000264 (Scite lists a correction and an erratum for this paper)
- Wang, X., Kuchmizhak, A., Li, X., Juodkazis, S., Vitrik, O., & Kulchin, Y. (2017). Laser-induced translative hydrodynamic mass snapshots: Noninvasive characterization and predictive modeling via mapping at nanoscale. *Physical Review Applied, 8*(4), 044016. https://doi.org/10.1103/physrevapplied.8.044016
- Willis, D. A., & Grosu, V. (2005). Microdroplet deposition by laser-induced forward transfer. *Applied Physics Letters, 86*, 244103. https://doi.org/10.1063/1.1944895
- Zhao, J., & Hu, Y. (2019). Surface morphology formation of Ti films in laser-induced forward transfer. *Surface Topography: Metrology and Properties, 7*(2), 025022. https://doi.org/10.1088/2051-672x/ab295e
- Zhao, X., & Shin, Y. C. (2012). A two-dimensional comprehensive hydrodynamic model for femtosecond laser pulse interaction with metals. *Journal of Physics D: Applied Physics, 45*(10), 105201. https://doi.org/10.1088/0022-3727/45/10/105201
- Zhou, S., & Shen, H. (2026). Understanding deformation behavior of gold film induced by ultrafast laser with different fluences. *Journal of Laser Applications, 38*(2), 022001. https://doi.org/10.2351/7.0002052
