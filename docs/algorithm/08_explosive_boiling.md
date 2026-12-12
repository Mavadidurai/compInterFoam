# 8. Explosive boiling (layer marking, conversion, latent heat)

Source at commit `4fbae97`. Files:
- `src/explosiveBoiling.C` (563 lines) and `src/explosiveBoiling.H`;
- couplings in `src/twoPhaseMixtureThermo.C` (`addExplosiveBoiling()`), `src/alphaSuSp.H`, `src/advancedInterfaceCapturing.C` (pocket) and `src/compInterFoam.C` (calls, latent-heat iteration).

Inputs:
- `explosiveBoiling { enabled; Tspinodal; tau; }` in `system/controlDict`;
- it requires `phaseChangeCoeffs { saturationModel criticalEndpoint; Tcritical; pcritical; phaseChangeVolumeSource false; }` and `confinedVapourPocket { enabled true; pocketEOS vanDerWaals; }`.

Plan and reviews: [../superpowers/plans/2026-11-30-near-critical-closure.md](../superpowers/plans/2026-11-30-near-critical-closure.md), Tasks 5–7. **Off by default, and not used for any reported result.** None of the four cases has an `explosiveBoiling` dictionary or sets `Tcritical`, so enabling it in a case as it stands stops at start-up (`criticalTemperature()` is fatal without `Tcritical`, `compInterFoam.C:1544–1548`).

## What it computes

Laser heating raises the metal next to the glass far above the spinodal temperature T_spin = 0.9 T_c = 8,082 K. Real titanium there would undergo phase explosion: homogeneous nucleation turns the superheated liquid into a vapour–droplet mixture. This model:
1. **Marks the layer:** the superheated metal connected to the glass-side surface, T_l > T_spin and α > 0.5.
2. **Converts it into pocket vapour** at the rate ṁ = αρ/max(τ, Δt) [kg/(m³ s)]. The rate is limited by the energy available above the spinodal: below T_c a cell cannot vaporise more metal than its superheat pays for.
3. **Takes the latent heat** L(T) (Watson form, 0 above T_c) from the lattice.
4. **Adds the converted mass** to the trapped-vapour pocket of its radial bin ([06_vapour_pocket.md](06_vapour_pocket.md)).

## Algorithm

1. **Constructor checks** (`:34–184`). Fatal errors when:
   - `Tspinodal` or `tau` is not positive;
   - the old `enhancedLIFTPhysics` phase explosion is also on;
   - the pocket is off, or `pocketEOS` is not `vanDerWaals`;
   - `phaseChangeVolumeSource` is true (including its code default).

   The `explosiveLayer` and `explosiveBoilingMassSource` fields are registered only when enabled, so the default run is byte-identical.

2. **Start of each step** (`update()`, `:369–469`, called before the PIMPLE loop):
   1. **Mark the layer** from the state at the start of the step (`markLayer()`, `:185–368`):
      - **Candidates:** α > 0.5 and T_l > T_spin.
      - **Seeds:** candidates that are glass-side surface cells (`isGlassSideSurfaceCell`) *and* have a face neighbour with α ≤ 0.5 on the glass side (the face normal along `confinedVapourDirection`). The second condition was added because a round-off gradient seeded metal under a cooled surface cell (`:197–250`).
      - **Flood fill:** breadth-first through internal faces within each processor. Then swap the marks across coupled (processor, cyclic) faces with `syncTools::swapFaceList` and continue from newly reached cells, until no processor finds a new cell (global `returnReduce`, `:262–330`). Wedge, empty and wall faces keep the owner's own mark, so they cannot add cells.
   2. **Rate in each marked cell:**

      ṁ = αρ/max(τ, Δt)

      This is limited to the metal present (ṁΔt ≤ αρ). Below T_c it is also limited by the superheat:

      ṁ Δt (L(T_spin) + C_l ΔT/ρ) ≤ C_l α ΔT,  ΔT = T_l − T_spin

      The bound uses L(T_spin), the largest latent heat met before T_l falls to T_spin, and the metal that remains in the cell (`:390–440`).
   3. Record the start-of-step metal mass Σαρ V, for the metal-side balance.

3. **Couplings inside the step:**
   - **α** (`alphaSuSp.H`): S_u −= ṁ/ρ₁, explicit, with the rate taken out of `dgdt` ([03_interface_transport.md](03_interface_transport.md)).
   - **Lattice energy** (`twoPhaseMixtureThermo::addExplosiveBoiling()`, `:1552–1619`): q = L(T_l) ṁ, and `phaseChangeSource` −= q/(C_l α), so the lattice equation removes exactly qV ([02_two_temperature.md](02_two_temperature.md)). It runs after `computeMassTransfer()`, so the latent heat is not turned back into mass.
   - **Pocket:** each bin receives Σ ṁ V of its marked cells, with their temperature, and is counted as `pocketGain`. In local mode, converted mass from cells beyond `maxRadius` enters no bin: it is only logged (Part 2, finding 2).
   - **Latent-heat iteration** (`compInterFoam.C:1743–1792`, final outer iteration). L depends on the new T_l, so `mixture.correct()` and the lattice solve are repeated. It stops when the latent power changes by less than `latentTolerance` (1e-4), or after `latentCorrectors` (20) repeats.

4. **End of step** (`report()`, `:470–563`). One balance line per step:
   - converted mass Σ ṁ V Δt;
   - pocket gain;
   - metal-side loss = start mass − final mass + the nominal other α sources;
   - latent energy, the number of latent-heat corrections and the last relative change, the number of energy-limited cells, the cells whose latent drop exceeded their superheat by more than 1 K, and the cells cooled below T_spin − 1 K by the conversion.

   The layer size, the seeds and the rejected seeds are logged by `markLayer()` (`:359–365`), not by `report()`.

   At a write time the layer is marked again from the final state, so the written `explosiveLayer` belongs to the written α and T_l.

## Checks

| Check | Script | Result |
|---|---|---|
| layer starts at the glass-side surface, is contiguous and complete | `tools/benchmarks/check_explosive_layer.py` | 1-D column, 23 writes: pass; wedge serial against 4 processes: 62,010 cells, 64 marked, 0 different |
| converted = pocket gain | `check_explosive_balance.py` | difference 0 to 4e-15 |
| metal lost by α (measured from Σαρ V) = converted | `check_explosive_balance.py` | 1.3e-7 to 8.6e-7 over 50 ps; a build with half the sink fails with 0.5 |
| latent energy against L recomputed from the written T_l | `check_explosive_balance.py` | within 1e-4 |
| no cell ends far below T_spin because of the conversion | `check_explosive_balance.py` | the energy limit removed a 1,273 K undershoot; 1–2 steps per run end 1–5 K below T_spin − 1 K from conduction (warning) |
| pocket keeps the converted mass | `check_pocket_eos.py` | within 1.5e-12; restarts bounded at 1e-7 |

## Status and limits

- **No credible result yet.** With the van der Waals pocket the converted metal fills the gap to the equation of state's largest density, below the liquid density. The pocket pressure is then set by the 0.99/b limiter (0.5–0.7 TPa), and a 1-D film reaches about 2,000 m/s by 97 ps ([06_vapour_pocket.md](06_vapour_pocket.md)).
- **What it would take:** a real equation of state for the near-critical metal, or a compressible metal. That is approach C of the plan.
- **τ and p_c are unsourced** and only bracketed (τ = 0.1–10 ps, p_c = 0.36–1.44 GPa).

---

# Part 2: implementation in full

Source read at the current branch head:
- `src/explosiveBoiling.C` (563 lines);
- `src/twoPhaseMixtureThermo.C:1552–1620` (`addExplosiveBoiling()`);
- `src/alphaSuSp.H:28–122`;
- `src/advancedInterfaceCapturing.C:1276–1310, 1387–1505, 1648–1662, 1700–1795` (pocket inflow);
- `src/compInterFoam.C:1531–1548, 1688–1792, 2036–2056`.

**None of this runs in the four cases** (§2.2). The walkthrough describes what would run if it were enabled.

## 2.1 Where it runs

| When | Call | Line |
|---|---|---|
| start-up, once | constructor `explosiveBoiling(mesh, controlDict)`; fatal if enabled without the advanced interface capturing; `criticalTemperature()` called once so a missing `Tcritical` stops at start-up | `compInterFoam.C:1536–1548` |
| each time step, before the PIMPLE loop | `update(α₁, T_l, aic, ρ₁, C_l, L_b, T_b, T_c)`; it calls `markLayer()` first | `compInterFoam.C:1698–1706` |
| every `mixture.correct()` (start of each outer iteration, after the α solve, end of every `TEqn.H`) | `addExplosiveBoiling()`, after `computeMassTransfer()` | `twoPhaseMixtureThermo.C:993–996` |
| every α sub-cycle | `alphaSuSp.H` (included once per `alphaEqn.H`, before the MULES corrector loop: `alphaEqn.H:281`) | `alphaSuSp.H:42–122` |
| every `aic.correct()` (inside the α sub-cycles) | pocket inflow from every converted cell | `advancedInterfaceCapturing.C:1280–1310, 1440–1505, 1706–1791` |
| final outer iteration | metal mass after the α solve; latent-heat iteration | `compInterFoam.C:1718–1722, 1758–1792` |
| end of step | `report()`; at a write time `markLayer()` again | `compInterFoam.C:2042–2056` |

## 2.2 All inputs

| Key | Dictionary | Read at | Default | Cases | Check |
|---|---|---|---|---|---|
| `enabled` | `explosiveBoiling` | `:86` | false | absent in all 4 | — |
| `Tspinodal` | `explosiveBoiling` | `:87` | 8082 K (= 0.9 × 8980 K) | absent | > 0, fatal (`:160–172`) |
| `tau` | `explosiveBoiling` | `:88` | 1e-12 s | absent | > 0, fatal |
| `latentCorrectors` | `explosiveBoiling` | `:89` | 20 | absent | none |
| `latentTolerance` | `explosiveBoiling` | `:90` | 1e-4 (relative) | absent | none |
| `enablePhaseExplosion` | `enhancedLIFTPhysics` | `:102` | false | false | must be false, fatal |
| `confinedVapourPocket.enabled` | `advancedInterfaceCapturing` | `:116` | false | true (2-D), absent (1-D) | must be true, fatal |
| `confinedVapourPocket.pocketEOS` | `advancedInterfaceCapturing` | `:132` | `idealSaturated` | not set, so `idealSaturated` | must be `vanDerWaals`, fatal |
| `phaseChangeVolumeSource` | `phaseChangeCoeffs` | `:151` | true | false | must be false, fatal |
| `confinedVapourDirection` | `advancedInterfaceCapturing` | `:220` (`markLayer`) | (0 1 0) | (0 1 0) in 2-D | normalised; no check |
| `useAdvancedInterfaceCapturing` | top level | `compInterFoam.C` | true | true | must be true, fatal (`:1537`) |
| `Tcritical` | `phaseChangeCoeffs` | `criticalTemperature()` | none | **absent in all 4** | fatal at start-up (`:1547`) |
| L_b, T_b, C_l | `hf`, `Tvap`, TTM `Cl` | passed from `compInterFoam.C:1702–1705` | — | 9.1e6 J/kg, 3560 K, 2.5e6 J/(m³ K) | — |

To run it in a case, all of these would have to be added: `explosiveBoiling { enabled true; }`, `Tcritical` (and `pcritical` for the van der Waals pocket), and `pocketEOS vanDerWaals`. It would also need a 2-D case, because the 1-D columns have no pocket.

**Not checked:**
- `Tspinodal` < `Tcritical`;
- `latentTolerance` > 0;
- that `Tspinodal` matches 0.9 T_c when `Tcritical` is set to a value other than 8980 K. The default stays 8082 K.

## 2.3 `markLayer()` step by step (`:185–366`)

1. Return if disabled. Call `aic.updateGlassSideSurface()`, which refreshes the glass-side surface cache that `isGlassSideSurfaceCell` reads (`:197`).
2. **Candidates:** α > 0.5 and T_l > T_spin (cell values, start of the step).
3. **`gasOnGlassSide`** (`:215–260`). For each internal face, with d̂ the normalised `confinedVapourDirection` and tol = 1e-6 |S_f|:
   - if S_f·d̂ > tol and α_nei ≤ 0.5, the owner has gas on its glass side;
   - if S_f·d̂ < −tol and α_own ≤ 0.5, the neighbour has.

   Coupled patches use `patchNeighbourField()` the same way. Non-coupled patches (wall, wedge, empty) never set it, so metal touching a wall directly cannot seed.

   In the 2-D cases the glass is a 12 µm gas block (α = 0 above y = 20.0714 µm, `setFieldsDict`), so the top film cells do have gas on their glass side.
4. **Seeds:** candidate ∧ `isGlassSideSurfaceCell` ∧ `gasOnGlassSide`. Candidates on the glass-side surface without gas above them are counted as `rejected seeds`.
5. **Flood fill:** breadth-first search from the seeds over `cellCells`, adding unmarked candidates. Then exchange the marks across coupled faces (`syncTools::swapFaceList`), add candidate owner cells whose coupled neighbour is marked, and repeat. It stops when no processor adds a cell (`returnReduce(nNew) == 0`, `:326–340`).
6. **Write the layer:** `explosiveLayer` = 1 for marked cells and 0 otherwise. Store `nMarked_` (global). Log the layer cells, layer volume, fill passes, seeds and rejected seeds (`:359–365`).

The layer is therefore every candidate cell connected to a seed through candidate cells. It is not limited to a depth.

## 2.4 `update()` step by step (`:369–468`)

1. Return if disabled. Store C_l, L_b, T_b, T_c for `report()`. Call `markLayer()`. Reset the latent-correction counters.
2. Set rate = 1/max(τ, Δt), and L_spin = L_W(T_spin), using the Watson form

   L_W(T) = L_b ((T_c − T)/(T_c − T_b))^0.38 for T < T_c, and 0 otherwise (`nearCriticalClosure.H:16, 75`).

3. For each marked cell (layer > 0.5):
   - ā = clip(α, 0, 1);
   - S = ā ρ₁ · rate [kg/(m³ s)];
   - if T_l < T_c: ΔT = max(T_l − T_spin, 0), and

     S_max = C_l ā ΔT / ((L_spin + C_l ΔT/ρ₁) Δt)

     If S > S_max, set S = S_max and count `nLimited`.

   Unmarked cells get S = 0.
4. Set `converted_` = Σ S V · Δt (global). `nEnergyLimited_` = global count. `metalStart_` = Σ α ρ₁ V (global; α not clipped).

S (`explosiveBoilingMassSource`) is **held for the whole step**. It is not recomputed when α or T_l change inside the step.

**Size of the energy limit** with the case constants (L_b = 9.1e6 J/kg, T_b = 3560 K, T_c = 8980 K, C_l = 2.5e6 J/(m³ K), ρ₁ = 4506 kg/m³, τ = Δt = 1 ps, α = 1).

First, L_spin:

L_spin = 9.1e6 × ((8980 − 8082)/(8980 − 3560))^0.38 = 9.1e6 × 0.1657^0.38 = 9.1e6 × 0.505 = 4.60e6 J/kg

Then, per T_l:

| T_l [K] | ΔT [K] | S_τ = ρ/τ [kg/(m³ s)] | S_max [kg/(m³ s)] | S_max/S_τ | latent drop L_W(T_l) S Δt/C_l [K] |
|---|---|---|---|---|---|
| 8200 | 118 | 4.51e15 | 6.33e13 | 0.014 | 110 (< 118) |
| 8500 | 418 | 4.51e15 | 2.16e14 | 0.048 | 314 (< 418) |
| 8900 | 818 | 4.51e15 | 4.05e14 | 0.090 | 297 (< 818) |

Worked check for the first row:

S_max Δt = 2.5e6 × 118 / (4.596e6 + 2.5e6 × 118/4506) = 2.95e8 / (4.596e6 + 6.55e4) = 2.95e8 / 4.661e6 = 63.3 kg/m³

so S_max = 6.33e13 kg/(m³ s).

So below T_c the energy limit, not τ, sets the rate: at most 1.4–9 % of the cell's metal per step. Above T_c only τ applies, and with τ = Δt the whole cell converts in one step.

## 2.5 Couplings inside the step

1. **`addExplosiveBoiling()`** (`twoPhaseMixtureThermo.C:1552–1620`), in every `mixture.correct()`:
   - If `explosiveBoilingMassSource` is not registered (disabled), it clears the rate, sets the latent power to 0 and sets `explosiveActive_` false.
   - It needs the `Tl` field (fatal otherwise).
   - For each cell with S > 0:
     - r = S/ρ₁ [1/s], with ρ₁ from `thermo1_->rho()`;
     - `explosiveRate_` = r; `phaseChangeVolumetricRate_` += r; `dgdt_` += r;
     - if ā > VSMALL and C_l > SMALL: q = L_W(T_l) S, `phaseChangeSource_` −= q/(C_l ā), and latent power += qV.
   - The lattice equation multiplies `phaseChangeSource` by α C_l ([02](02_two_temperature.md)), so the lattice loses exactly qV per cell. That differs from the HK latent heat, which is α-weighted ([04](04_phase_change.md) Part 2, finding 1).
   - `dgdt_` is reassigned from `computeMassTransfer()` just before this call, so repeated `correct()` calls do not accumulate r.
2. **α equation** (`alphaSuSp.H:42–97`). For each cell:
   - dgdt_PC = dgdt − r;
   - Su −= r (explicit; the explosive part is **not** made implicit);
   - the rest of the phase change (dgdt_PC − dgdtComp) goes through the bounded Sp/Su form as before ([03](03_interface_transport.md)).

   The comment explains the choice: the implicit form would remove ṁVΔt/(1 + Δt/τ) instead of ṁVΔt.

   With an HK sink in the same cell (Sp < 0), MULES removes r Δt/(1 + |Sp| Δt). α is clipped to [0, 1] after the solve. Both effects appear in the metal-side balance.
3. **Metal-side balance terms** (`alphaSuSp.H:106–121`), final outer iteration only, once per α sub-cycle:

   `explosiveOtherSource` += Σ ((Sp + div U) α + Su_condensation) ρ₁ V · Δt_sub

   It uses α at the start of the sub-cycle, so it is a nominal (explicit) estimate of the implicit terms.

   After the α sub-cycles of the final outer iteration, `explosiveMetalAfter` = Σ α ρ₁ V (`compInterFoam.C:1718–1722`).
4. **Pocket** (`advancedInterfaceCapturing.C`):
   - The evaporated mass excludes r: g = max(dgdt − r, 0) (`:1300–1307`).
   - The converted mass rate per cell is S V (`:1308–1311`).
   - **Local mode** (`:1440–1450, 1500–1504`): each converted cell's S V goes to its radial bin, with T_l weighting. Cells with r > `maxRadius` (1e-5 m in the cases) go to `explBeyond`, are logged (`:1659`), and **enter no bin**.
   - **Uniform mode** (`:1706–1791`): every converted cell contributes to the single pocket.
   - The pocket advances by t_now − t_pocket the first time it is called at a new time. Within the α sub-cycles that sums to Δt per step. `explosivePocketGain_` += (converted rate in bins) × dt_step.
5. **Latent-heat iteration** (`compInterFoam.C:1743–1792`), final outer iteration, only if `nMarked() > 0`:
   ```
   nCorr = 0
   loop:
     latentUsed = latent power now stored (from the correct() that preceded the last lattice solve)
     mixture.correct()                      # recompute L_W at the T_l of the last solve
     latentNow  = latent power
     change     = |latentNow − latentUsed| / max(|latentNow|, |latentUsed|, VSMALL)
     if change ≤ latentTolerance or nCorr ≥ latentCorrectors: break
     nCorr += 1
     TEqn.H; ttm.solve(...); setClTTM        # re-solve from the old time level
   setLatentCorrection(nCorr, change)
   explosiveLatent = latentUsed · Δt
   ```
   - At most `latentCorrectors` (20) extra thermal solves.
   - Hitting the cap is not an error. The last `change` is logged.
   - `latentUsed` is the latent power of the source that the final lattice solve actually used. The extra `mixture.correct()` also re-evaluates HK evaporation, `dgdt` and the recoil inputs at the post-solve T_l for the rest of the final outer iteration (finding 3).

## 2.6 `report()` step by step (`:470–561`)

1. Return if disabled.
2. For each cell with S > 0, with ā = max(min(α, 1), VSMALL) and the final T_l:

   ΔT_lat = L_W(T_l) S Δt/(C_l ā)

   - `nBeyond` += 1 if ΔT_lat > T_l,old − T_spin + 1 (the latent drop exceeded the start-of-step superheat by more than 1 K).
   - `nCooled` += 1 if T_l < T_spin − 1 and T_l + ΔT_lat ≥ T_spin − 1 (the conversion took the cell below T_spin − 1 K). Track the lowest such T_l.
3. Reduce over processors. Print, with 12 digits:
   - t, converted, latent [J], pocket gain [kg], Δt;
   - latent corrections (change);
   - energy-limited cells, `nBeyond`, `nCooled` (lowest T_l);
   - metal loss = `metalStart_` − `explosiveMetalAfter`;
   - other α sources;
   - metal-side converted = metal loss + other sources.

   `tools/benchmarks/check_explosive_balance.py` parses this line.
4. Back in `compInterFoam.C:2054`: at a write time, `markLayer()` runs again so the written `explosiveLayer` matches the written α and T_l. The next step's `update()` marks it again anyway.

## 2.7 Safeguards

- Five fatal configuration checks (§2.2) plus two at start-up in `compInterFoam.C`.
- Rate limits:
  - metal present: S Δt ≤ ā ρ, from rate ≤ 1/Δt;
  - energy: below T_c, S_max;
  - α clipped to [0, 1] in S;
  - ρ floored at SMALL in S_max;
  - ā floored at VSMALL in `report()`;
  - latent sink skipped for ā ≤ VSMALL.
- All sums are global (`returnReduce`), and the flood fill crosses processors, so the layer does not depend on the decomposition (checked: wedge serial against 4 processes, 0 different cells).
- Fields are registered only when enabled, so a disabled run is unchanged.

## 2.8 Findings

1. **Off in every case, and not runnable as the cases stand.** No case has the dictionary, none sets `Tcritical`, and `pocketEOS` is the default `idealSaturated`, which is fatal for this model. Nothing in the reported results depends on this code.
2. **Converted mass beyond `maxRadius` is removed from the metal but enters no pocket bin** (local mode, `advancedInterfaceCapturing.C:1446–1449`). It is only logged. `converted` and `pocketGain` in the balance line would then differ by that amount. The tests in Part 1 (difference ≤ 4e-15) show it did not happen in those runs. A layer reaching r > 10 µm in the 2-D mesh (r up to 8 µm, `blockMeshDict`) is not possible, because the mesh ends before `maxRadius`. So this is a latent leak, not an active one [High for the code path; High that it cannot occur on the current 2-D meshes].
3. **The latent-heat iteration changes more than the latent heat.** Its `mixture.correct()` re-evaluates HK evaporation, `dgdt` and everything else in `correct()` at the post-solve T_l. On the normal path the last `correct()` of the thermal block is the one at the end of `TEqn.H`, before `ttm.solve`. So with explosive boiling on, the final pressure solve sees phase-change rates from a later T_l than with it off. That is arguably more consistent, but it is a side effect not mentioned in the comment [Medium: order read from the code, effect not run].
4. **S is frozen for the step, but the latent sink per unit metal grows as α falls.** `addExplosiveBoiling()` divides q by the current ā. The energy limit accounts for this by bounding with the remaining metal and L_spin (comment `:394–409`). The `report()` checks (`nBeyond`, `nCooled`) measure what is left. Part 1 records 1–2 steps per run ending 1–5 K below T_spin − 1 K, attributed to conduction.
5. **The `Tspinodal` default is not tied to `Tcritical`.** 8082 K = 0.9 × 8980 K only for that T_c. If a case set a different `Tcritical` and no `Tspinodal`, the spinodal would not be 0.9 T_c. No check catches T_spin ≥ T_c either. In that case L_spin = 0 and the energy limit reduces to the metal-present limit.
6. **The metal-side balance is nominal.** "Other α sources" uses α at the start of each sub-cycle for implicit terms. That explains the residual of 1e-7 to 9e-7 (relative) rather than round-off. The check still catches a halved sink (0.5).

## 2.9 Confidence check

| Claim | Confidence | Why |
|---|---|---|
| §2.1–2.6 match the code | High | read line by line at the branch head |
| Off and not runnable in all four cases | High | grep of all `controlDict`s: no `explosiveBoiling`, no `Tcritical`, no `pocketEOS` |
| Energy-limit numbers | High for the arithmetic | from the code formula with the case constants; T_c = 8980 K is inferred from the 8082 K default, since no case sets it |
| Finding 2 cannot occur on the current 2-D meshes | High | `blockMeshDict` x-extent 7.99 µm < `maxRadius` 10 µm |
| Finding 3 (side effect of the iteration) | Medium | call order read; size not run |
| Finding 6 (cause of the 1e-7 residual) | Medium | consistent with the explicit estimate; not isolated by a test |
