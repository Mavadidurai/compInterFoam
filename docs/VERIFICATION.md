# Verification

1. [What is checked here, and what is not](#1-what-is-checked-here-and-what-is-not)
2. [The tests and their results](#2-the-tests-and-their-results)
3. [How to repeat the tests](#3-how-to-repeat-the-tests)
4. [Defects found and corrected](#4-defects-found-and-corrected)
5. [Open points](#5-open-points)

---

## 1. What is checked here, and what is not

| Question | Name | Answered here? |
|---|---|---|
| Does the code solve its equations correctly? | code verification | **largely**: the laser source, the two-temperature model (with k_e = C_e D_e), evaporation, recoil, surface tension, viscosity and Galilean invariance against exact solutions, an independent code or hand calculations (§2). Not covered by a test: the Drude k_e path, the gas–metal exchange, and the mass balance of the trapped-vapour pocket |
| How large is the numerical error of a production run? | solution verification | **partly**: a three-mesh study of the launch to 315 ps (§2.4), an energy and mass balance (§2.4), drop benchmarks at several resolutions, and a drop impact on a wall at three resolutions and on the cells of the LIFT meshes (§2.5). The tear and the flight after about 4 ns have been computed on one mesh only (§5) |
| Are these the right equations for fs-LIFT? | validation | **no**: no comparison with measurements is included |

**Which code version the numbers belong to.** The rows marked *released code* were run with the code in this repository, including fixes 8 and 9 of [CODE_REVIEW.md §1](CODE_REVIEW.md#1-defects-that-change-results) unless stated. The other rows were run during development, before the corrections to the interface transport (the density update and the interface normal of the compression, §4) and before fixes 8 and 9. Those corrections do not touch the laser, evaporation or recoil code, and the 1-D two-temperature test repeated after fix 8 gave a peak electron temperature of 6649 K (6636 K before; finite-difference code 6672 K), so the earlier results for these parts still apply.

---

## 2. The tests and their results

### 2.1 Laser heating and two-temperature model

| Part | Test | Reference | Result |
|---|---|---|---|
| Laser energy | total energy deposited in a 1-D film | analytic value, 1473.7 J/m² | 1470.3 J/m² (−0.2 %) |
| Laser radial profile | deposited power against r at 0.5 ps (2-D) | exp(−2r²/w₀²), w₀ = 3 µm | largest deviation 0.0002 (relative) for r < 6 µm |
| Laser depth profile | decay of the deposited power with depth | exp(−a·d) | decay constant reproduced exactly inside the film; the first cell at the glass side is 1.2 % low |
| Electron and lattice temperatures | 1-D column against the independent finite-difference code `tools/ttm_fd_1d.py`, same inputs (*released code*) | finite-difference solution | peak electron temperature at the glass side 6636 K against 6672 K (−0.5 %); electrons and lattice meet (within 5 %) at 0.500 ps against 0.496 ps (+0.8 %) |
| Energy conservation of the two-temperature model | change of the electron and lattice energy against the absorbed energy, 1-D | exact balance | 99.5 % of the energy retained over 20 ps with conduction active |

### 2.2 Evaporation and recoil

| Part | Test | Reference | Result |
|---|---|---|---|
| Evaporation flux (Hertz–Knudsen) | every evaporating cell of a 2-D run (100 cells, 1986–5129 K), and a hand calculation | the formula | ratio 1.000000 (0.999999–1.000002); hand check 4249 against 4246 kg/(m² s) |
| Recoil pressure 0.54 · p_sat | every recoil cell of a 2-D run, and a hand calculation | the formula | ratio 0.9989; hand check 5.96 against 5.95 MPa. The 0.1 % difference comes from the gas constant: the recoil uses k_B/m = 173.7 J/(kg K), the evaporation the input 174 J/(kg K) |
| Latent heat | lattice energy lost against the latent plus sensible heat of the evaporated metal, 1-D | energy balance | 1.6 times the latent heat alone, against about 1.4 expected from the latent and sensible heat: 14 % apart, not explained |
| Force on the film | time integral of the logged force budget against the change of the film momentum, mesh-study case (*released code*) | Newton's second law | 0.969 (L2) and 0.977 (L3) over 2–315 ps; 0.959 on L1 over 0–305 ps. The residual shrinks with the cell size (§5). Before fix 9 the budget was 1.65 times the film's momentum change, because it also counted the push on the receiver; an earlier test on the superseded reference run (0.99, 0.96, 0.94 over 42–402 ps) used the recoil and vapour entries only |

### 2.3 Flow, interface and surface tension

Drop benchmarks: a liquid titanium drop (density 4515 kg/m³, viscosity 2.35e-3 Pa s, surface tension 1.64 N/m) of radius R = 0.2 µm in gas, with the laser, phase change, recoil, trapped vapour and gravity switched off. All other settings are those of the reference case. R/Δx is the number of cells per drop radius.

| Part | Test | Reference | Result (*released code*) |
|---|---|---|---|
| Surface tension, static | pressure jump of a static drop at 0.2 ns | Laplace law 2σ/R = 16.40 MPa | −2.75 % (R/Δx = 10), −3.80 % (20), −4.09 % (40). The error does not decrease under refinement (it grows slightly, to about −4 %): the curvature is computed from the gradient of α, a known limitation of this surface-tension method |
| Spurious velocity | largest velocity in the static drop | exactly 0 | 2.85 m/s (R/Δx = 10), 1.47 m/s (20), 1.40 m/s (40) |
| Metal volume | metal volume of the static and oscillating drops | exactly conserved | change below 1e-6 (static drop) and 3e-5 to 5e-5 (oscillating drop over 12 ns) |
| Inertia, surface tension and viscosity together | oscillation of a drop deformed into an ellipsoid (b/a = 1.2, mode l = 2) | Lamb: period 10.49 ns, decay time 15.4 ns | frequency 12.9 % below Lamb at R/Δx = 10 and 10.5 % below at R/Δx = 20 (approaching Lamb); damping rate 52 % and 70 % too low, not improving with refinement (§5) |
| Viscous term | single-phase flow along the axis in a pipe, u = U₀ J₀(kr), decaying in time | decay rate νk² = 1.0827e8 1/s | 1.0814e8 1/s over 5 ns (−0.12 %) |
| Continuity | divergence of the velocity in the film and in the drop | 0 | about 1e-3 1/s in the film; about 5 1/s in the drop, against a velocity gradient scale of 1e7 1/s |
| Galilean invariance | 1-D column (2.23 nm film cells) moving as a whole at −170 m/s, laser off | velocity −170 m/s and pressure 1e5 Pa everywhere, for all time | velocity −170.000 m/s; pressure within 0.1 % of 1e5 Pa at 10 ps and within 0.001 % at 30 and 100 ps; metal volume exactly conserved. Before the density correction (§4) the metal carried a false pressure of −1.2e8 to −1.6e8 Pa, close to −ρU² = −1.3e8 Pa |
| Interface compression on a moving interface | 1-D film with a smeared 40 nm interface layer, moving at −170 m/s; one setting changed at a time | the compression must re-sharpen the layer | after the correction of the interface normal (§4): 19 partly filled cells at 0.5 ns with `cAlpha 2` against 26 with `cAlpha 0`. Before the correction, every setting gave identical results |
| Parallel and restart | serial against 3 and 4 processes with different decompositions; restart from a written time | identical results | identical to 8 digits; a restart reproduces the uninterrupted run |

### 2.4 Solution verification of the mesh-study case

Case `cases/fsLIFT_332mJ_Ti_meshStudy`, meshes L1 / L2 / L3 with 62,010 / 124,200 / 248,252 cells (refinement ratio √2 in both directions), all fixes (*released code*). Full record: [INVESTIGATION_LOG.md](INVESTIGATION_LOG.md) §9 and §11; data: [`figures/fsLIFT_332mJ_Ti_meshStudy/data/fixes8and9/`](../figures/fsLIFT_332mJ_Ti_meshStudy/data/fixes8and9/).

| Quantity at 315 ps | L1 / L2 / L3 | Result |
|---|---|---|
| Film momentum | 9.116 / 9.104 / 9.061 × 10⁻¹³ kg m/s | spread 0.6 %; the change grows on the finer pair, so no order or GCI can be given |
| Speed within 1 µm of the axis | 396.3 / 389.6 / 389.5 m/s | converged, L2–L3 0.03 % |
| Film thickness on the axis | 68.84 / 68.88 / 68.90 nm | converged, GCI 0.02 % |
| Peak lattice temperature | 19,183 / 19,778 / 20,044 K | monotonic, GCI 1.3 % |
| Kinetic energy | 1.300 / 1.285 / 1.267 × 10⁻¹⁰ J | spread 2.6 % |

| Balance (L1) | Result |
|---|---|
| Laser energy deposited | 326.04 pJ against 326.24 pJ requested (wedge), −0.06 % |
| Evaporation heat against the latent heat of the mass lost | 92 % at 30 ps |
| Energy not accounted for | −0.8 % (0.51 ps), −2.3 % (30 ps), −4.0 % (315 ps), −7.1 % (2.16 ns) of the laser energy (§5) |
| Metal volume | −0.098 % over 0–315 ps, all by evaporation |
| Time step | L2 at three largest time steps (0.595, 1.0, 1.68 ps): momentum within 0.4 %, GCI 0.2 % (before fix 8) |

Figures: [`figures/verification/static_drop.png`](../figures/verification/static_drop.png), [`oscillating_drop.png`](../figures/verification/oscillating_drop.png), [`ttm_column_vs_fd.png`](../figures/verification/ttm_column_vs_fd.png).

### 2.5 Drop impact on a rigid wall

**Why.** In the rigid-receiver run ([INVESTIGATION_LOG.md §16](INVESTIGATION_LOG.md#16-rigid-receiver-impact-of-run-as-jet-on-a-wall-27-nov)) the metal that lands disappears from pictures drawn at α = 0.5 within about 3 ns. This test separates two questions: does the solver compute a drop impact correctly when the drop is resolved, and what happens to the same drop on the cells of the LIFT meshes?

**Set-up** (`tools/benchmarks/make_impact.sh`, *released code*). The settings and titanium properties are those of the mesh-study case (ρ = 4506 kg/m³, μ = 2.35e-3 Pa s, σ = 1.613 N/m), with the laser, phase change, recoil, trapped vapour, gravity and breakup diagnostics switched off.
- **Drop.** A sphere of diameter D = 0.22 µm (the jet diameter of the LIFT runs), moving at v₀ = 495 m/s towards the wall (the tip speed at contact in the rigid-receiver run), centred 0.2 µm above it. The initial α is the exact volume fraction of each cell inside the sphere, so the metal volume is that of the sphere on every mesh (within 0.02 %).
- **Wall.** Patch `substrate` at y = 0: no slip, 300 K, contact angle with `constantAlphaContactAngle` (θ measured through the metal). The top and the side are open at 1e5 Pa.
- **Domain.** Axisymmetric wedge, r = 0–0.6 µm, y = 0–0.5 µm, square cells of 11, 5.5 and 2.75 nm (D/Δ = 20, 40, 80). On the LIFT cells the domain radius is 2 µm, because the smeared metal reaches r = 0.6 µm.
- **Numbers.**
  - We = ρ v₀² D / σ = 4506 × 495² × 0.22e-6 / 1.613 = 150.6.
  - Re = ρ v₀ D / μ = 4506 × 495 × 0.22e-6 / 2.35e-3 = 208.8.
  - Oh = √We / Re = 0.059.
  - Time unit D / v₀ = 0.444 ns; t* = (t − t_contact) v₀ / D, with t_contact the first write with a wall cell above α = 0.5.
- **Measured** (`impact_analyze.py`, at every write, 0.05 ns to 2 ns and 0.2 ns to 6 ns).
  - β = 2 r_cl / D: r_cl is the outer edge of the outermost wall cell with α > 0.5. It overstates the contact radius by half a cell on average, so β is overstated by about Δr / D (0.05, 0.025 and 0.013 on the three meshes).
  - The largest pressure on the wall cells.
  - The metal in cells with α > 0.5, against all the metal.

**Reference.** Correlations for the largest spread factor β_max at We = 150.6 and Re = 208.8:
- Pasandideh-Fard et al. (1996), β = √((We + 12) / (3(1 − cos θ) + 4 We / √Re)): 1.94, 1.91 and 1.86 at θ = 60°, 90° and 140°;
- Scheller & Bousfield (1995), 0.61 (Re² Oh)^0.166: 2.25;
- Roisman (2009), 0.87 Re^0.2 − 0.40 Re^0.4 We^−0.5: 2.26;
- Laan et al. (2014), Re^0.2 √P / (1.24 + √P) with P = We Re^−0.4: 2.25.

These were fitted to millimetre drops. The drop here is 0.22 µm across, comparable to the mean free path of the air (about 70 nm, Kn ≈ 0.3), which the continuum gas of the model does not represent. [The formulas above are quoted from memory and have not been checked against the papers.]

| Case | Cells (Δr × Δy) | β_max at t* | Largest wall pressure | Metal volume, change over 6 ns | At 6 ns |
|---|---|---|---|---|---|
| D/Δ = 20, θ = 90° | 11 × 11 nm | 2.60 at 1.9 | 1,809 MPa | −8e-5 | a drop again, r_cl 0.11 µm, height 0.18 µm |
| D/Δ = 40, θ = 90° | 5.5 × 5.5 nm | 2.50 at 1.7 | 2,394 MPa | −7e-6 | a drop, r_cl 0.11 µm, height 0.19 µm |
| D/Δ = 80, θ = 90° | 2.75 × 2.75 nm | 2.50 at 1.9 | 3,040 MPa | −7e-6 | a drop, r_cl 0.11 µm, height 0.21 µm |
| D/Δ = 40, θ = 60° | 5.5 × 5.5 nm | 2.60 at 2.0 | 2,389 MPa | −7e-6 | a drop, r_cl 0.16 µm, height 0.12 µm |
| D/Δ = 40, θ = 140° | 5.5 × 5.5 nm | 2.40 at 1.6 | 2,365 MPa | −3e-4 | **lifting off**: r_cl 0.04 µm, height 0.33 µm, moving away from the wall at 35 m/s |
| cells of mesh C | 49 × 15 nm | 2.67 at 1.35 | 1,384 MPa | −8e-4 | a drop, but 40 % of its metal is in cells below α = 0.5; largest α 0.74 |
| cells of mesh L1 (run A, rigid run) | 49 × 71 nm | 1.34 at 0.56 | 373 MPa | +4e-6 | **no cell above α = 0.02**: 95 % of the metal is in the wall cell layer, still spreading; 90 % of it within r = 1.2 µm, about 1 nm of metal per area |

Results:
- **The resolved drop is computed correctly in kind.** It spreads, recoils into a drop again within 6 ns and conserves its metal. The contact angle moves β_max the right way (60°: 2.60, 90°: 2.50, 140°: 2.40), by about as much as Pasandideh-Fard's formula gives (1.94 to 1.86) and little, as expected when inertia dominates. The 140° drop leaves the wall.
- **β_max is mesh-converged at about 2.49, 10–34 % above the correlations.** β_max is 2.60, 2.50 and 2.50 on the three meshes. D/Δ = 40 and 80 give the same contact radius, 0.275 µm. Corrected for the half-cell bias (Δr / D), the values are 2.55, 2.48 and 2.49. Against the correlations, 2.49 / 2.26 = 1.10 and 2.49 / 1.86 = 1.34. The excess is therefore not a resolution error. It may come from the solver, from the gas (Kn ≈ 0.3) or from applying millimetre correlations at this scale [not resolved].
- **The largest wall pressure is not mesh-converged.** It grows with refinement (373, 1,384, 1,809, 2,394 and 3,040 MPa; a factor of 1.32 and then 1.27 per halving of the cells), at the first write after contact. In an incompressible liquid, the pressure where a curved surface first touches a wall is not bounded by the mesh [theory recalled, not checked]; a real liquid is limited by its compressibility, which the model lacks (the metal is incompressible). The 508 MPa ≈ ½ρv² of the rigid-receiver run is therefore a property of the 49 × 71 nm cells, not of the impact. The pressure is also sampled only at the writes (every 0.05 ns = 0.11 t*), so each value is a lower bound of the peak.
- **On the L1 cells the drop is not resolved, and it vanishes from α = 0.5 pictures.** The drop is 4.5 cells wide and 3.1 cells tall there. At contact it is smeared over the first cell layer:
  - from 0.8 ns, 97–100 % of the metal is in the wall cell layer, and no cell is above α = 0.5;
  - the largest α falls to 0.30 at t* = 2 and to 0.02 by 6 ns;
  - the metal keeps spreading along the wall at about 180–240 m/s instead of pulling back: 90 % of it is within r = 0.32 µm at 0.8 ns, 0.66 µm at 2 ns and 1.2 µm at 6 ns. At 6 ns that is V / (π r²) = 0.005568 µm³ / (π × 1.2² µm²) ≈ 1 nm of metal per area. The resolved drop pulls back to a contact radius of 0.11 µm;
  - the metal is conserved (+4e-6);
  - the impact is not decelerated correctly: at 0.85 ns the α-weighted speed of the metal towards the wall is still 278 m/s (D/Δ = 40: 8 m/s), and its kinetic energy is 1,792 fJ of about 3,070 fJ at the start (D/Δ = 40: 148 fJ). In the wall cell layer the α-weighted cell velocity points into the wall at 260–360 m/s up to 1 ns. Why the momentum into the wall is not removed is not established. A likely cause [not tested] is that a drop only 3 cells tall cannot resolve the pressure gradient that stops it.

  This is the "disappearing" deposit of the rigid-receiver run: the metal is still there, but below the level that α = 0.5 draws.
- **On the cells of mesh C** (15 nm vertically) the drop stays visible. It spreads to β_max = 2.67, within one radial cell (0.22 in β) of the resolved runs, but 20–40 % of its metal is in partly filled cells. The recoil has the wrong shape: at t* = 8 the metal is a ring with an empty centre, while the resolved drop is a single mound (`drop_impact_sections.png`). It is back on the axis by 6 ns.

Figures: [`drop_impact.png`](../figures/verification/drop_impact.png) (spread factor, contact angle, visible metal, film thickness on the axis) and [`drop_impact_sections.png`](../figures/verification/drop_impact_sections.png) (α of every cell at t* = 0, 1, 2, 4 and 8, resolved against the cells of C and L1). Data: [`figures/verification/data/drop_impact/`](../figures/verification/data/drop_impact/).

---

## 3. How to repeat the tests

Load the OpenFOAM environment and build the solver first ([USER_GUIDE.md §1](USER_GUIDE.md#1-building-the-solver)). Run the commands from the repository root; `RUNS` is any empty directory.

**Drop benchmarks** (the case builder copies the reference case and switches the laser and phase change off):

```bash
RUNS=$HOME/benchmarks; mkdir -p $RUNS && cd $RUNS
B=/path/to/compInterFoam-fsLIFT/tools/benchmarks
# static drop at R/dx = 10, 20, 40: <dir> <cell size nm> <aspect b/a> <end time s> <largest time step s>
bash $B/make_drop.sh sd_dx20 20 1 4e-10 2e-12 && (cd sd_dx20 && compInterFoam > log.run)
bash $B/make_drop.sh sd_dx10 10 1 4e-10 2e-12 && (cd sd_dx10 && compInterFoam > log.run)
bash $B/make_drop.sh sd_dx5   5 1 4e-10 1e-12 && (cd sd_dx5  && compInterFoam > log.run)
# oscillating drop at R/dx = 10 and 20
bash $B/make_drop.sh os_dx20 20 1.2 1.2e-8 1e-11 && (cd os_dx20 && compInterFoam > log.run)
bash $B/make_drop.sh os_dx10 10 1.2 1.2e-8 5e-12 && (cd os_dx10 && compInterFoam > log.run)
for c in sd_dx20 sd_dx10 sd_dx5 os_dx20 os_dx10; do xvfb-run -a pvpython $B/drop_analyze.py $c; done
python3 $B/fit_osc.py os_dx20 os_dx10        # frequency and damping against Lamb
python3 $B/plot_benchmarks.py $RUNS          # figures/verification/static_drop.png, oscillating_drop.png
```

Run times on one core: 0.5 min (sd_dx20), 2 min (sd_dx10), about 10 min (sd_dx5), 3 min (os_dx20), about 25 min (os_dx10).

**Viscous term:**

```bash
bash $B/make_drop.sh vt_dx20 20 1 5e-9 1e-11
cd vt_dx20 && sed -i 's/^writeFormat .*/writeFormat     ascii;/' system/controlDict
rm -rf 0 && cp -r 0.orig 0 && postProcess -func writeCellCentres -time 0 && cd ..
python3 $B/make_vt.py vt_dx20 && (cd vt_dx20 && compInterFoam > log.run) && python3 $B/vt_analyze.py vt_dx20
```

**Drop impact on a wall** (§2.5). Arguments: `<dir> <Δr nm> <Δy nm> <contact angle deg> [v0 m/s] [D µm] [domain radius µm]`.

```bash
RUNS=$HOME/impact; mkdir -p $RUNS/csv
B=/path/to/compInterFoam-fsLIFT/tools/benchmarks
bash $B/make_impact.sh $RUNS/d11_t90   11   11   90
bash $B/make_impact.sh $RUNS/d5.5_t90  5.5  5.5  90
bash $B/make_impact.sh $RUNS/d5.5_t60  5.5  5.5  60
bash $B/make_impact.sh $RUNS/d5.5_t140 5.5  5.5  140
bash $B/make_impact.sh $RUNS/d2.75_t90 2.75 2.75 90
bash $B/make_impact.sh $RUNS/liftA_t90 49   71   90 495 0.22 2.0   # cells of mesh L1 near the receiver
bash $B/make_impact.sh $RUNS/liftC_t90 49   15   90 495 0.22 2.0   # cells of mesh C
for c in d11_t90 d5.5_t90 d5.5_t60 d5.5_t140 liftA_t90 liftC_t90; do bash $B/run_impact.sh $RUNS/$c; done
bash $B/run_impact.sh $RUNS/d2.75_t90 4     # 4 processes; restartable
for c in d11_t90 d5.5_t90 d5.5_t60 d5.5_t140 d2.75_t90 liftA_t90 liftC_t90; do
  xvfb-run -a pvpython $B/impact_analyze.py $RUNS/$c $RUNS/csv/$c.csv; done
python3 $B/plot_impact.py $RUNS/csv figures/verification/drop_impact.png
xvfb-run -a pvpython $B/impact_snapshots.py $RUNS/csv figures/verification/drop_impact_sections.png \
  "d2.75_t90=2.75 nm cells" "liftC_t90=cells of mesh C" "liftA_t90=cells of mesh L1"
```

Run times on one core: about 11 min (D/Δ = 20), about 50 min each (D/Δ = 40, three at once), 2–6 min (LIFT cells); D/Δ = 80 about 1 h 55 min on 4 processes.

**1-D columns:** see [USER_GUIDE.md §3](USER_GUIDE.md#3-the-one-dimensional-test-cases).

**Force on the film** in a run with `momentumBudget true`:

```bash
xvfb-run -a pvpython tools/metal_momentum.py cases/fsLIFT_332mJ_axisymmetric 4.2e-11,1.02e-10
```

The change of the printed momentum between two times is compared with the time integral of the `recoil` entry of the `momentumBudget` lines in the solver log over the same interval.

---

## 4. Defects found and corrected

These defects were found by the tests above, or by inspecting development runs. The released code contains every correction. The results of the reference case in `figures/fsLIFT_332mJ_axisymmetric/` were produced before the corrections of [CODE_REVIEW.md §1](CODE_REVIEW.md#1-defects-that-change-results) and are superseded ([RESULTS.md §3](RESULTS.md#3-the-earlier-reference-case-superseded)).

| Defect | How it was found | Correction |
|---|---|---|
| The recoil force was applied at half strength: the recoil pressure sits in the surface cell only, and the linear face average gave each of the two interface faces half of it | the force balance on the film | face value from the larger neighbour (`recoilFaceInterpolation localMax`, default) |
| A false film edge at the outer boundary: an inflow condition with α = 0 cut the film open there, and the surface tension of that edge pushed on the film | the force balance; a per-step force budget located the force at r = 7–8 µm | `zeroGradient` for α on the outer boundary |
| Surface tension applied in a band only one cell wide around the interface missed about 17 % of the force, at every resolution | static and oscillating drop | band three cells wide (`surfaceTensionBandLayers 3`, default) |
| The interface compression flux was transported like a velocity: α became unbounded (up to 2.7), and the clipping that followed deleted 9 % of an oscillating drop's metal in 12 ns | metal volume of the oscillating drop | standard OpenFOAM form of the flux (`stockCompressionFlux true`, default); the volume is now exactly conserved |
| The density was updated inside the sub-cycles of the α equation. A moving interface then carried a false pressure of −ρU² | Galilean test; a run-away of the leading film surface | density updated once, after the sub-cycles |
| The interface compression used an interface normal built once at the start of the run, so it had no effect on a moving interface. The tip of the moving dome smeared out to α ≈ 0.5 | compression test on a moving interface; a smeared dome tip | the current interface normal is used |
| The optional pressure clamp overwrote the pressure after the pressure solve, so the velocity no longer satisfied continuity, and a development run crashed | a crash at 647 ps | `pressureClamp false` |
| The electron conductivity k_e = C_e · D_e grows with T_e even when electrons and atoms are at the same temperature: 10–17 times too high in a hot film, so the film first moved the wrong way | comparison with the finite-difference code | Drude form k_e = k_e0 · T_e/T_l (option `ke0`) |
| Temperature limits of 10,000 K were reached with the 10 nm absorption depth and removed energy | energy balance | limits raised to 50,000 K |
| The first optical inputs were wrong: reflectivity 0.35 instead of 0.428, and an absorption coefficient of 1.07e7 1/m (93 nm depth) of unknown origin (it is not 2k/λ = 1.65e7, k/λ or 2πk/λ) instead of 4πk/λ (1.035e8 1/m, 9.7 nm) | a check of the inputs against the optical constants of titanium | corrected inputs in the reference case |
| The temperature equations were skipped after the pulse: a solver tolerance of 1e-6 to 1e-8 was above the residual, so 0 iterations were made and the temperature froze | 1-D energy budget; solver logs | tolerance 1e-14 |
| With the physical laser inputs the run failed within 2–6 ps | development runs | cause: the mass source of the unverified phase-explosion sub-model; switched off |
| One trapped-vapour pocket for the whole spot pushed a 7.4 µm-wide region as a rigid plug, which tore at the cold edge | development runs | one vapour column per radial ring (`mode local`) |
| The wedge received the energy of a bounding box rather than of its 5° sector | laser energy test | exact sector share (`beamCoverage geometric`, default) |
| Forced iterations of the α solver on an already converged system produced NaN | development runs | `minIter 0` |
| T_e and T_l were carried by the mixture flux. At a receding metal surface it carried gas cells (reset to ambient temperature) into the hottest metal cells, at a rate set by the cell size: the film momentum changed by about 6 % per mesh level | mesh study; a rerun without temperature transport removed the mesh dependence | carried by the metal flux of the α equation in advective form (`temperatureAdvectionFlux metal`, default); the Galilean heat loss of a moving film fell from 3.0 % to 0.06 % in 90 ps (fix 8) |
| The trapped-vapour pressure was also applied to the receiver's top surface, and the receiver area was added to the pocket rings | the logged force budget was 1.65 × the film's momentum change; the receiver gained momentum before any signal could cross the gap | only surfaces above `filmMinHeight` belong to the pocket (fix 9); the budget then closes within 2–4 % |

---

## 5. Open points

1. **Damping of the drop oscillation.** The oscillation frequency approaches Lamb's value as the mesh is refined, but the damping is several times too weak. The viscous term alone is exact (§2.3), so the cause is in the interface numerics: the spurious velocities of the surface-tension discretisation are as large as the oscillation velocity at R/Δx = 10. A more accurate curvature (height functions, or a geometric interface reconstruction) would be needed. This matters for any study of how a liquid neck breaks.
2. **Tear and flight on one mesh only.** The mesh study covers 0–315 ps. The tear of the dome wall (about 4 ns) and the flight were computed on the coarsest mesh only, where the wall is about one cell thick at the tear and the cap is thinner than one cell from about 7 ns. Run C, refined along the flight path (15 nm vertical cells), finished: the bulk of the jet flies within 3 % of run A's speed, but a thin thread at the tip arrives 3 ns earlier, so the arrival time is not mesh-converged ([RESULTS.md §2](RESULTS.md#2-runs-in-progress)). The radial resolution of the tear is not yet addressed.
3. **Interface compression settings.** `cAlpha 2`, `compressionLimiter 0.5` and the compression band were chosen during development, before the compression worked on moving interfaces, and have not been re-tuned since. With these values the effective compression coefficient is min(2, 0.5) = 0.5 ([MODEL.md §7.1](MODEL.md#71-volume-fraction-transport)).
4. **Residual of the force budget.** The extra 60–75 % of the logged budget seen in the superseded run was the pocket pressure on the receiver (fix 9). With the fix the logged total closes to 0.96–0.98 of the film's momentum change; the residual shrinks with the cell size, which fits the α weighting of the interface cells, but this is not proven.
5. **Energy residual.** About 4 % of the laser energy is not accounted for at 315 ps and 7 % at 2.16 ns (§2.4). It is taken to be the mismatch between the temperature transport with the metal flux and the transport of α between steps, two terms of about 40 % of the laser energy each that cancel in exact arithmetic. This is not proven. Its effect on the momentum has not been measured, and the balance has not been repeated on L2 and L3.
6. **Net surface-tension force after the tear.** The continuum-surface-force term summed over all cells is zero before the dome wall breaks and −0.57 × 10⁻¹³ kg m/s over 3.96–7.59 ns after it, on L1. It acts mainly on metal smeared over partly filled cells, and it causes about 45 % of the momentum rise after the tear ([INVESTIGATION_LOG.md §14](INVESTIGATION_LOG.md#14-why-the-film-momentum-keeps-rising-after-the-tear-22-nov)). The α-weighted logged budget gives the wrong sign there and must not be used after the tear.
7. **Drop impact.** The largest spread factor of a resolved drop on a wall converges at about 2.49, 10–34 % above the correlations (§2.5). The cause is not known: the solver, the continuum gas at Kn ≈ 0.3, or millimetre correlations applied at 0.2 µm. The film at the centre during the recoil is not converged either: at least 12–14 nm on D/Δ = 20 and 40, but 5 nm on D/Δ = 80. The largest wall pressure grows with refinement, as expected for an incompressible liquid, so no impact pressure from this model is a converged number. On the cells of mesh L1 a drop of the jet's size is not decelerated correctly and ends up as a layer about 1 nm thick (metal per area) spread over the wall.
