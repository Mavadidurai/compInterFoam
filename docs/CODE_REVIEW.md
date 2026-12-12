# Code review of compInterFoam-fsLIFT

Reviewed: commit `5844a69` (every file in `src/`, `tools/`, `cases/` and `docs/`). Each finding was checked against the code and, for the MULES item, against the OpenFOAM v2406 sources. The corrected solver was compiled with OpenFOAM v2406 and tested (§8).

**Status:** ✅ fixed · ❌ not fixed (reason given) · ℹ️ the review's claim was corrected.

**Effect on the old run:** what the issue did to the reference results in `figures/` and the docs, which were produced before the fixes. The reference case has not been rerun with all fixes; the current results come from the mesh-study case ([RESULTS.md](RESULTS.md)).

---

## 1. Defects that change results

| # | Issue | Status | Reason and fix | Effect on the old run |
|---|---|---|---|---|
| 1 | The lattice equation had an extra term C_l(T_l^old − T_l)/τ in every evaporating cell, with τ = 1e-12 s. The case key `relaxationTime` was not the one read (`evapRelaxationTime`) | ✅ | It multiplied the heat capacity of those cells by 1 + Δt/τ: 2× at Δt = 1 ps, 3.5× at 2.5 ps, and the energy audit did not count it. Removed; the evaporation sink is now explicit. That is stable: its stiffness time is ≥ 33 ps at the 10 kK cap, against Δt ≤ 2.5 ps | **Active.** The surface cells that set the vapour pressure heated and cooled 2–3.5× too slowly |
| 2 | The trapped-vapour pocket received only 25–50 % of the mass that evaporation removed from the film | ✅ | The film sink uses the geometric interface area. The pocket used j·\|∇α\|·V with a Gauss gradient, which gives half that area at a sharp step and less at a smeared one. The pocket inflow is now ρ_m·dgdt·V, exactly the mass the α equation removes | **Active.** The ideal-gas pocket pressure was too low wherever it, not p_sat, set the pressure |
| 3 | `MULES::correct` was given the full source, so evaporation was applied again in every correction pass | ✅ | Stock v2406 `VoF/alphaEqn.H` passes −Sp·α here. Now the same | **Not active**: item 4 kept the correction off |
| 4 | `MULESCorr` was switched off at the first femtosecond step and stayed off for the whole run, although `fvSolution` says `true`; a restart could switch it on again | ✅ | `alphaEqn.H` overwrote the run-long variable. It now uses a per-step copy (the same for `icAlpha`, `scAlpha`) | **Active.** The old run used plain explicit MULES throughout. The corrected run uses the MULES correction whenever Δt > 1 ps (the flight stage) |
| 5 | The laser energy was normalised over ∫Q dV, but the two-temperature model deposits α·Q | ✅ | Partly filled cells absorbed less than the pulse energy. Now normalised over ∫α·Q dV | Small while the film was sharp: the deposited energy was within 0.2 % |
| 6 | Recoil started at 3560 K, but evaporation removes mass and latent heat from 1941 K | ✅ | Recoil now acts in the same cells as evaporation | Negligible: below 3560 K the recoil is ≤ 0.055 MPa |
| 7 | Two specific gas constants: 174 in the evaporation flux, 173.6 (k_B/m) in the recoil and the pocket | ✅ | One value (174 J/(kg K)) everywhere | Recoil 0.1 % low, pocket pressure 0.2 % low |
| 8 | With `advectTemperatures true`, T_e and T_l were carried by the mixture flux φ (commit `3b42c29`) | ✅ | At a receding metal surface φ carries gas cells, whose temperature is reset to ambient, into the hottest metal cells, at a rate set by the cell size. Now carried by the metal flux of the α equation (`alphaPhi10`) in advective form; `temperatureAdvectionFlux mixture` keeps the old form for comparison | **Active.** A 1-D film at 1500 K moving at −170 m/s lost 3.0 % of its heat in 90 ps (0.06 % now). In the mesh study (L1, 315 ps) the film momentum was 32 % low and the axis speed 34 % low, and the momentum spread over three meshes was 11.9 % (0.55 % after the fix) |
| 9 | The trapped-vapour pressure was also applied to the receiver's top surface (commit `ec3a64d`) | ✅ | `glassSide()` in `advancedInterfaceCapturing.C` selected every surface with metal below and gas above; `filmMinHeight` was used only for the film velocity average. The receiver surface (300 K, not evaporating) got the pocket pressure, up to about 1 GPa, and its area was added to each pocket ring, roughly doubling the ring volume. Now `glassSide()` also requires the cell to lie above `filmMinHeight`, in both `local` and `uniform` modes | **Active from about 3 ps.** Mesh-study L1 at 305 ps: film momentum 23.5 % low, kinetic energy 56 % low, axis speed (r < 1 µm) 25 % low. The receiver was pushed away from the film and gained 0.68 × the film momentum by 315 ps, so the logged momentum budget was 1.65 × the film's momentum change |

---

## 2. Other logic problems

| Issue | Status | Reason and fix | Effect on the old run |
|---|---|---|---|
| The compression-limiter override came after the limiter had been applied | ✅ | It did nothing. Removed; the effective compression coefficient is min(c_α, λ) = 0.5, as documented | None |
| Gas velocity clipped to 2000 m/s by default in every cell with α < 0.1, after the flux was built | ✅ | It does not conserve momentum and made U and φ disagree. Now off by default and applied before the flux | None: gas speeds stayed near 200 m/s |
| `pressureClamp false` still applied an "emergency clamp" at ±7.5 GPa; the default was `true` | ✅ | "Off" now means off: p is never modified, a non-finite p stops the run. The default is `false` | Very probably none: the bounds are 14× the largest pressure (524 MPa) |
| `alphaMin`, temperature offsets and smoothing were silently overwritten for femtosecond cases | ✅ | The femtosecond defaults now apply only to keys missing from the dictionary, and are reported | Active: `alphaMin` 0.01 was replaced by 0 |
| The global energy check left out the laser input and the latent heat | ✅ | Its warning fired on every heating step. Both sources are now included | None (diagnostic) |
| The time step was limited only by `maxCo` and `maxDeltaT`, although the docs listed `maxAlphaCo` and `maxThermalCourant` | ✅ | `maxAlphaCo` now limits Δt over interface cells (stock VoF form). `maxThermalCourant` bounds only the gas–metal exchange; the docs now say so | None: with maxAlphaCo 0.5 > maxCo 0.2 the new limit does not bind |
| `gasMetalExchangeCoeff` Function1 looked up inside its own sub-dictionary | ✅ | Now looked up in the parent dictionary, like `Ce` and `G` | None: no case uses that form |
| Phase-explosion and plasma sub-models defaulted to **on** when their switch was missing | ✅ | Default is now off (both are unverified) | None: the cases switch them off |
| Saha prefactor 2^1.5 too large; critical density 1.1e27 m⁻³ (the value for 1 µm light) | ✅ | Saha: 2(g_i/g_0)λ⁻³. Critical density at 343 nm: 1.115e27/0.343² = 9.5e27 m⁻³ | None: plasma model off |
| Different defaults for the same key: `maxTe` (4000 / 3500 / 20000), `metalFractionFloor`, `metalAmbientBlendWidth`, `clampRecoil` | ✅ | One default each | None: the cases set these keys |
| ℹ️ The review said the Kapitza gas–metal exchange is "effectively off" | corrected | It is off at sharp interfaces, in cells with α < 0.5 and above 3560 K, but **active in partly filled interface cells (0.5 ≤ α < 1) below 3560 K**. That describes the Kapitza coefficient. After `TEqn.H`, the coefficient keeps a floor of 1e6 W/(m³ K) in every interface-mask cell, including those excluded cells (negligible; [algorithm/02a_TEqn.md](algorithm/02a_TEqn.md), finding 1) | Active in those cells |

---

## 3. Messages and comments that were wrong

| Issue | Status | Fix |
|---|---|---|
| Pulse-width check printed "10 fs" but tested 0.1 fs, and only warns | ✅ | Message corrected; `laserProperties` comments now say the checks only warn |
| `laserProperties` said a peakIntensity mismatch aborts the run | ✅ | The code rewrites `pulseEnergy` and warns; the comment now says so |
| Debug print every 10 steps inside a per-cell loop, claiming "~90 kg/m²/s at 5000 K" (the inputs give 537) | ✅ | Removed |
| Stale comments: missing dgdt feedback, "SLM: argon … powder" headers, references to files not in the repository, "the predictor uses grad(p_rgh + recoil)", "stock solver double-counts surface tension", "opt-in" next to "default on", "maxSource set to zero" | ✅ | Corrected |
| Garbled characters in two messages; π as 3.14159; k_B as 1.38e-23 | ✅ | Corrected |

---

## 4. Documentation and reported numbers

| Issue | Status | Fix |
|---|---|---|
| "Metal volume changed by −0.0135 %" included the 8 µm metal receiver | ✅ | For the film alone it is about **−1.5 %** (0.0135 / 0.885 % film share). README, RESULTS, MODEL and VALIDATION corrected |
| MODEL.md: electron diffusion across the film 0.05 ps | ✅ | (71.4 nm)² / 10⁻⁴ m²/s = **51 ps** |
| MODEL.md: absorbed fraction 0.5717; electron sub-step "at most 1 fs" | ✅ | 0.5713; the sub-step is ≤ 1 fs only in stage 1, then Δt/20 (50–125 fs) |
| VERIFICATION.md: the old absorption coefficient 1.07e7 1/m "from 2k/λ" | ✅ | 2k/λ = 1.65e7; the origin of 1.07e7 is unknown, now stated |
| Overclaims: "the code is verified", "converging" (two meshes), the Laplace error "settles" (it does not decrease: −2.75, −3.80, −4.09 %), a 14 % gap called "consistent", "four inputs" against "three" | ✅ | Reworded; the untested paths (Drude k_e, gas–metal exchange, pocket mass balance) are named |
| 4515 kg/m³ called "solid titanium at room temperature" (that is 4506); "the liquid is 7.7 % less dense" (7.1 %; 7.7 % is the expansion) | ✅ | Corrected |
| The mesh-study case has different inputs and a different radial mesh, so it is not an error bar for the reference result | ✅ | USER_GUIDE and VALIDATION say so |
| The mass counted in the detached droplet grows by 3.3 % between 13.4 and 19.8 ns | ✅ | Now stated in RESULTS as a sign of α smearing |

---

## 5. Case inputs

| Issue | Status | Fix |
|---|---|---|
| Keys the solver never reads: 15 in `fvSolution`, `relaxationTime` and `logRecoilSuppression` in `controlDict`, `temporalShape` and `spatialShape` in `laserProperties`, `Tsol`, `Tliq`, `Tvap`, `hf`, `kappa` in `thermophysicalProperties.metal`, `sigma`, `icAlpha`, `scAlpha` in `transportProperties` | ✅ | Removed from all four cases (each checked against `src/`) |
| Unread `metal{}` and `air{}` blocks in `thermophysicalProperties`; Ti density 4500 in two places | ✅ | Removed; one density per case |
| Unused files: `dynamicMeshDict`, `refineMeshDict`, two inactive `fvOptions` entries, an empty topoSet `focusBox` | ✅ | Removed |
| Gas density 1.2 in `transportProperties` against 1.1614 in the thermo file | ✅ | 1.1614 (the value only enters a switched-off term) |
| Kapitza model used argon values for a gas called air (383 / 1.7 = 225 m/s; argon's sound speed is about 322 m/s) | ✅ | Air: 1.1614 kg/m³ × 347 m/s |
| ρ·C_p = 2.93e6 against C_l = 2.5e6, and three metal conductivities | ❌ | The metal C_p and conductivity enter only the gas-temperature equation, which does not act back on the flow or the two-temperature model. Documented |
| `donor` declared `wall` in `blockMeshDict` but open in `0/` | ❌ | No effect with laminar flow; changing it would change the reference mesh |

---

## 6. Duplicated and dead code

| Issue | Status |
|---|---|
| 13 copy-pasted mass-weighted property functions; γ and W mass-weighted, which is physically wrong | ✅ Three helpers; γ = C_p/C_v, C_p/C_pv and 1/W = ΣY_i/W_i of the mixture |
| Two ~90-line α sub-cycle branches differing by one call | ✅ One code path |
| Repeated blocks: laser α test, pulse centre, pulse-train windows, recoil clamp, exchange cut-offs, vaporisation-temperature aliases, `simulationType` parsing | ✅ Each in one place |
| Dead code: unreachable LTS block, unused recoil clamp, no-op δ round trip, discarded C_e update, `explosionFluxMultiplier`, commented-out dynamic-mesh code and its libraries | ✅ Removed |
| Registry lookups inside per-cell loops; a message printed on every call | ✅ Hoisted; printed once |
| Process tracker: hard-coded 1941/3560 K, "PLASMA" and "SOLIDIFICATION" phases the model cannot produce, plume detected from T_l (held at ambient in gas), a "turbulent KE" that was not a fluctuation energy, `maxSource` labelled kg/(m³ s), header re-written after every restart | ✅ Corrected (column now `fluctuation_KE_nJ`) |
| Analysis tools hard-coded ρ = 4515 and σ = 1.64 | ✅ Read from the case |
| `postProcess.H` is the openfoam.org 2016–2018 version | ❌ `compInterFoam.C` relies on a macro this copy defines; it affects only the `-postProcess` option |
| `incidenceAngle` was read but unused; a Fresnel fallback with hard-coded constants (n = 2.0, k = 2.8, light from air) was used when `reflectivity` was missing | ✅ Both removed. `reflectivity` (or `transmission`) is now required; every case sets it, so no number changes. **Not yet compiled** |

---

## 7. Not fixed

| Issue | Reason |
|---|---|
| Gas–metal exchange energy: the gas gained the exchange heat per full cell volume, the lattice lost α times it | ✅ **Now fixed (after the tests of §8; compiled; no visible effect on the two 1-D tests, which do not exercise it, see §7c).** The lattice now loses exactly the field the gas gains (per cell volume, in the metal cells), and the energy audit uses the same term. It **changes results** in partly filled interface cells below 3560 K, so the reference rerun started before this commit does not include it. The energy involved has not been quantified |
| `postProcess.H`, `donor` patch type, metal C_p and conductivity | No effect on any run (reasons in §5 and §6) |

---

## 7a. Later clean-up

These follow the tests of §8. They compile with OpenFOAM v2406 (`wclean; wmake`: no errors, no warnings). They were compared with `main` (`9052889`) on the Galilean test (0 to 100 ps) and the 1-D column (0 to 20 ps), one binary per step (§7c). The other benchmarks of §8 and the reference case have **not** been rerun with them.

| Issue | Status | Fix | Changes results? |
|---|---|---|---|
| Unreachable `if (LTS)` branch in the time loop | ✅ | Removed (`createFields.H` already rejects `localEuler`) | No |
| `he()` returned a null reference with a warning | ✅ | Fatal `NotImplemented`, as in the stock solver | No |
| `try/catch` around `rhoThermo::New` that could never catch | ✅ | Removed | No |
| Per-step laser energy check compared one step with ten whole pulses | ✅ | Removed; the end-of-pulse check remains | No |
| `verbose` looked up from `controlDict` in three places | ✅ | The solver's switch is used | No |
| Single-pocket (`uniform`) mode averaged p_sat by area, the ring mode by evaporated mass | ✅ | Both by evaporated mass | Only in `uniform` mode, which no case uses |
| About 440 lines of gas-temperature projection behind `enableTClamp`, used by no case and never tested | ✅ | Removed; `enableTClamp true` is now a fatal error; the key is removed from the cases | No |
| Only the negative part of the continuity residual is applied in the gas temperature equation | ❌ | Kept on purpose (a positive part would weaken the matrix diagonal in nearly empty cells); now explained in a comment | – |
| α clipped again before and after each `alphaEqn.H` | ✅ | The repeated clips are removed | No |
| Boilerplate "REASONING" comments in `0.orig/Te`, `Tl` | ✅ | Removed | No |
| The metal band of the laser model was taken from cell **centres** | ✅ (separate commit) | Taken from cell extents. Before, the absorption depth started in the middle of the first film cell: after the energy rescale that cell received 7.6 % too little and the deeper cells 4.4 % too much (reference mesh). The total absorbed energy is unchanged | **Yes, slightly.** Leave this commit out until the running reference case has finished if the published run must match the code |

## 7b. Minor items

Compiled as above. With these changes the 1-D column (`column1D_laser_TTM`, 0 to 10 ps, which contains the whole pulse) gives bit-identical T_e, T_l, T, p, α, U, ρ, recoil pressure, evaporation flux and gas–metal flux, and an identical tracking file, compared with the binary of §7a.

| Issue | Status | Fix | Changes results? |
|---|---|---|---|
| The plasma model used a fixed 343 nm for the critical density | ✅ | The wavelength of the laser model is passed in | Only with the plasma model on (no case) |
| `explosionMultiplier` was read but the flux used a fixed factor of 100 | ✅ | The input is used (default 100) | Only with phase explosion on and another value |
| `recoilTempOffset` could not have any effect (recoil starts at T_melt, and the offset had to be ≥ 0) | ✅ | Removed; a warning is printed if the key is given; removed from the cases | No |
| `phaseChangeRelaxCoeff` and `TlOld` passed through the two-temperature model unused; field `phaseChangeRelaxCoeff` written but used by nothing; `dtFloor` only limited that field | ✅ | Removed; `dtFloor` gives a warning and is removed from the cases. `evapRelaxationTime` stays: it still sets the 10τ grace time of the phase-change window | No (one output field fewer) |
| Leftovers of local time stepping (`LTS`, `trDeltaT`, `trSubDeltaT`, `localEuler` branches in `alphaEqn.H`) and two commented-out recoil blocks in `pEqn.H` | ✅ | Removed; `localEuler` is still rejected at start-up | No |
| A cell counted as metal for the laser band when α > 10⁻⁶, so a trace of metal next to the film moved the start of the absorption depth by a whole cell | ✅ | New laser input `metalFractionCutoff`, default 0.5 | **Not for a sharp film** (identical on the 1-D column). It differs once metal with 10⁻⁶ < α < 0.5 lies in the beam during a pulse; that situation has not been run |
| Thresholds of the progress labels were bare numbers | ✅ | Named in one place; "approaching melt" is 0.773 T_melt (1500 K for titanium) | Labels only |
| `liftProcessTracking.csv` was written relative to the start directory | ✅ | Written in the case directory | Only the file location with `-case` |
| The energy check weights its sources with α, the solver with α above the metal cutoff (10⁻⁶) | ❌ | Not changed: the two differ by at most the cutoff fraction | – |

## 7c. Comparison with `main` on the two 1-D tests

Four binaries (OpenFOAM v2406, no warnings), each case run with the inputs of its own commit: `main` (`9052889`), the clean-up (`59bb572`), the laser band (`e1925fa`), the gas–metal exchange (`a0b444e`).

| Step | Galilean test, 0–100 ps | 1-D laser column, 0–20 ps |
|---|---|---|
| `main` → clean-up | bit-identical | bit-identical (all written fields, tracking file) |
| clean-up → laser band `e1925fa` | bit-identical (laser off) | peak T_e 6639.7 → 6649.0 K (+0.14 %; the finite-difference code gives 6672 K, so −0.48 % becomes −0.34 %); peak T_l 6322.1 → 6329.1 K (+0.11 %); peak pressure 33.64 → 33.95 MPa (+0.9 %), largest difference +1.3 % at 0.51 ps; evaporated mass at 20 ps +0.16 %; differences below 1 K after 10 ps |
| laser band → exchange `a0b444e` | bit-identical (uniform 300 K, no exchange) | no visible difference (T_e, T_l, T identical as written; p within 10⁻³ Pa) |

All four Galilean runs keep U = −170 m/s exactly and p within 0.5 Pa of 10⁵ Pa.

**The exchange fix is not tested by these cases.** The error it removes is (1 − α) times the exchange heat in partly filled cells. In the column the only such cell has α ≥ 0.9968, and in the Galilean test there is no heat exchange, so the result says only that the fix does no harm here. Its size in the reference case, where the interface smears, is still not quantified.

---

## 8. Tests of the corrected solver (output)

| Test | Output |
|---|---|
| Compilation, OpenFOAM v2406 (`wclean; wmake`) | no errors, no warnings |
| Galilean invariance: film at −170 m/s, 0–100 ps | velocity exactly −170 m/s; pressure within 5 × 10⁻⁶ of 10⁵ Pa |
| 1-D laser and two-temperature column against the independent finite-difference code | peak electron temperature 6640 K against 6672 K (−0.5 %); electrons and lattice meet at 0.500 ps against 0.496 ps (+0.8 %); unchanged by the fixes |
| Clean-up (§3, §6) against the binary used for the rerun | all written fields (U, p, p_rgh, α, T_e, T_l, T) bit-identical on the Galilean test and the 1-D column: the clean-up changes no number |
| Static drop, Laplace pressure jump (MULES correction now active) | −2.75 % at R/Δx = 10, −3.80 % at R/Δx = 20: the same as before the fixes; drop volume within 1×10⁻⁴ % |
| Oscillating drop against Lamb, R/Δx = 10 | frequency −12.9 %, damping −52 %: the same as before (the weak damping is a known open point); volume within 3×10⁻³ % |
| Viscous decay of a velocity field | decay rate 0.9988 of the exact value at 5 ns (0.12 %), the same as before |
| Force on the film in the corrected reference run | change of momentum against the recoil and vapour impulse: 1.7 % (2–102 ps) and 4 % (102–202 ps); before the fixes the worst interval was 6 % |
| Vapour-pocket mass balance in the corrected reference run (fix 2) | pocket mass / metal lost by the film = 0.98–1.02 from 2 to 16 ps; afterwards lower, as designed (vapour above p_sat condenses; the gap side evaporates into the open gas). Before the fix the pocket received about half |
| Corrected reference run against the old one, launch | trapped-vapour pressure on the axis 961 MPa at 26 ps (old: 524 MPa, the factor ≈ 2 expected from fix 2); film speed on the axis about 10–30 % higher (205 against 185 m/s at 0.45–0.65 ns); no NaN, no fatal error, no energy-balance warning |
| Reference case rerun to 20 ns | not completed: no finished run or result of it is recorded. It ran without fixes 8 and 9, so its results would be superseded as well. Not restarted; the mesh-study case replaced it ([RESULTS.md](RESULTS.md)) |
| Fix 8, film moving at −170 m/s with a temperature step (1000 K / 1800 K), 90 ps | heat change: metal flux +1.17 %, film at rest (reference) +1.38 %, mixture flux −2.47 %; interior temperature 1407.8–1418.1 K (metal flux) against 1409.9–1420.4 K (at rest) and 1370.1–1374.1 K (mixture flux) |
| Fix 8, 1-D laser and two-temperature column against the finite-difference code | peak electron temperature 6649 K against 6672 K (−0.3 %); electrons and lattice meet at 0.500 ps against 0.496 ps (+0.8 %): unchanged (the film barely moves in this test) |
| Fix 9, mesh-study L1 from 0 to 5 ps with and without the change | receiver: pocket pressure 485 MPa → 0, momentum −8.1 × 10⁻¹⁵ → −3.7 × 10⁻¹⁷ kg m/s at 5 ps. Logged momentum budget per 1 ps window: matches film + receiver within 0.2 % before, film alone within 0.4 % after. Film identical up to 3 ps; 3.1 % more momentum gained in 4–5 ps after the fix |
| Fix 9, L1 continued to 305 ps | logged momentum budget within 4.1 % of the film's momentum change (0–305 ps); the difference is attributed to the α weighting of interface cells in the budget, not confirmed |
| Mesh study with fixes 8 and 9 (L1/L2/L3 to 315 ps) | momentum 9.116 / 9.104 / 9.061 e-13 kg m/s, spread 0.6 % but not in the asymptotic range (no GCI); axis speed converged at 389.5 m/s; budget within 2.3–3.1 % |

---

## 9. Targeted reading of the force and energy paths (22 Nov)

Read after the mesh study with fixes 8 and 9, to look for errors that a mesh study cannot show (an error that is the same on every mesh converges too). Source: `src/advancedInterfaceCapturing.C`, `src/twoTemperatureModel.C`. Nothing here has been changed.

| Finding | Where | Effect on the mesh-study case |
|---|---|---|
| Recoil acts only in cells that evaporate (`|jNet| > massRateEps`), relaxed with `recoilRelax 0.7` against the previous step | `calculateRecoilPressure` | Intended; no smoothing, cap or clamp is active in this case |
| Recoil and the pocket pressure are set to zero for `t > laserEndTime + 50 ps` | `advancedInterfaceCapturing.C:609` | **None here** (`laserEndTime 5e-8`, beyond the run end). It does act in cases with a short `laserEndTime`, e.g. the 1-D tests (2e-10) |
| Saturation cap of the local pocket: vapour above p_sat is removed from the bin mass (`pocketBinMass_[b] = pSat*Vb/(R_specific*Tv)`); the mass and its latent heat are not returned to the film | `advancedInterfaceCapturing.C:1331` | Mass and energy are not conserved there. Size on L1, 0–315 ps: the pocket holds the equivalent of 0.006 → 0.004 µm³ of titanium, against a film of 14.3 µm³, so below 0.05 % of the film mass [estimate, not tracked directly] |
| Built-in energy check compares with the total metal energy, tolerance `energyTolerance 0.02` | `twoTemperatureModel.C:1208–1221`, case `controlDict` | **Too weak to detect a film error**: the total is dominated by the receiver, so 2 % of it is many times the laser energy. It never warned, and that says nothing |
| "Cumulative laser energy" adds the laser energy at every inner coupling sweep (`nInnerCouplingSweeps 3`), so it reports 3× the deposited energy | `twoTemperatureModel.C:1092` | Reporting only; the field is not used in the equations |
| The electron heat capacity Ce = γ·Te (γ = 318) is evaluated at the start of each sub-step, not at its midpoint | `twoTemperatureModel.C` | Hypothesis for part of the 0.8 % energy lost in the solve during the pulse (§11 of `INVESTIGATION_LOG.md`); not tested |

The laser deposition itself is correct: the energy diagnostics give 326.04 pJ absorbed in the 5° wedge against 4.1089e-8 J × (1 − 0.42832) / 72 = 326.24 pJ expected (−0.06 %).
