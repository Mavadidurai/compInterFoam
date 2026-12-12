# 10. Older optional sub-models (phase explosion, plasma, droplet breakup)

Source at commit `4fbae97`. Files: `src/enhancedLIFTPhysics.C` (867 lines) and `src/enhancedLIFTPhysics.H`. Inputs: `enhancedLIFTPhysics { phaseExplosionCoeffs; plasmaIonizationCoeffs; dropletBreakupCoeffs; }` in `system/controlDict`. The object exists only if `enhancedLIFTPhysics` is present (`createFields.H:807`), and each sub-model only if its sub-dictionary is present. Background: [MODEL.md §10](../MODEL.md).

**None of these sub-models affects any reported result.**
- **2-D cases** (mesh study, axisymmetric): phase explosion and plasma are off.
- **1-D columns** (`column1D_laser_TTM`, `column1D_galilean_test`): phase explosion and plasma are **on** (`enablePhaseExplosion true`, `enablePlasmaModel true`). They never activate, because their thresholds act on T_l:
  - T_spin = 8550 K and T_ion = 30,000 K;
  - in the TTM column the peak electron temperature is 6636 K (VERIFICATION §2), and T_l cannot exceed the electron peak;
  - the Galilean column has no laser.

  The threshold sweep copies the mesh-study `controlDict`, so it has them off (`tools/benchmarks/make_threshold.sh:22`). See Part 2, finding 1.
- **All four cases:** droplet breakup is on, but only as a diagnostic. It writes fields and does not change α, because `applyAlphaRedistribution` is false, its default.

They are documented here so a reader knows what the code would do if they were switched on. **None of their constants has a source, and none has been verified.**

## Phase explosion (`enablePhaseExplosion`, off)

`updatePhaseExplosion()` (`:544–627`), called from `updateAll()` in each PIMPLE outer iteration with T = T_l. For every cell with T_l > T_spin and α > 0.5:
1. ξ = min((T − T_spin)/(T_c − T_spin), 1); `explosionIndicator` = ξ.
2. **Mass source field** `explosiveMassSource` = min((ρ/τ_exp) exp(10ξ), ρ/Δt) [kg/(m³ s)]. The factor 10 has no source; τ_exp = `tau_explosion`, default 1 ps. **Nothing reads this field.** It is computed, logged and written only, and that holds in every commit since the first. The model acts only through steps 3 and 4 (Part 2, finding 2).
3. **Pressure** p_exp = p_crit ξ², with p_crit = `p_critical`, default 120 MPa, no source. It is added to the predictor's total pressure (`UEqn.H:18–30`) and to the corrector's face force (`pEqn.H:198–212`).
4. **Evaporation boost:** in cells with ξ > 0.01, the Hertz–Knudsen flux of [04_phase_change.md](04_phase_change.md) is multiplied by 1 + (`explosionMultiplier` − 1) ξ, default 100 (`twoPhaseMixtureThermo.C`).

With the physical laser inputs this model made runs fail within 2–6 ps, attributed to its mass source ([VERIFICATION.md §4](../VERIFICATION.md)). Since the mass-source field is not used, the mechanism was presumably the ×100 evaporation boost of step 4 or the pressure [UNCERTAIN: development runs, not repeatable here]. It is replaced by [08_explosive_boiling.md](08_explosive_boiling.md), and the two cannot be enabled together.

## Plasma (`enablePlasmaModel`, off)

`updatePlasma()` (`:629–712`). For cells with T_l > `T_ionization` (default 30,000 K) and α > 0.1:
1. **Number density** n = ρ/m_atom, with ρ the mixture density (`atomicNumberDensity` is read and printed but not used). Ionization degree from a Saha equation (`sahaIonization()`, `:426–467`), with ionization energy 6.82 eV.
2. **Electron density** n_e = α_ion n. **Plasma pressure** p = 2 n_e k_B T, added to the momentum like the explosion pressure.
3. **Shielding** = 1 − exp(−n_e/n_c), with the critical density n_c = 1.115e27/(λ/1 µm)² m⁻³ (9.5e27 m⁻³ at 343 nm). The laser model multiplies the intensity in that same cell by 1 − shielding (`femtosecondLaserModel.C:1729–1740`). The beam behind the cell is not attenuated ([01_laser.md](01_laser.md)).

## Droplet breakup (`enableDropletBreakup true`, diagnostics only)

`updateBreakup()` (`:714–805`) and `calculateWeberNumber()` (`:511–542`):
1. **Characteristic length** of the metal from the α gradient (`calculateCharacteristicLength()`, `:469–509`). **Weber number** We = ρ |U|² L/σ.
2. **Breakup indicator** where We exceeds `We_critical` (default 10), 0.01 < α < 0.99 and T_l ≥ T_melt: indicator = min((We − We_c)/We_c, 1), droplet diameter max(L/√We, `minJetDiameter`), rate = |U|/(`breakupTimeCoeff` · L). Fields `WeberNumber`, `breakupIndicator`, `dropletDiameter` and `breakupRate` are written.
3. **`applyBreakup()`** (`:807–851`, called after the PIMPLE loop, `compInterFoam.C:1857`) returns at once unless `applyAlphaRedistribution` is true. If it were on, it would move α towards 0.5 by 0.01 × indicator per step in cells with indicator > 0.1. That creates or destroys metal without a source term, which is why it is off.

---

# Part 2: implementation in full

Source read at the current branch head:
- `src/enhancedLIFTPhysics.C` (867 lines) and `src/enhancedLIFTPhysics.H`;
- the consumers: `createFields.H:806–824`, `compInterFoam.C:1801–1815, 1857–1863`, `UEqn.H:19–30`, `pEqn.H:201–212`, `twoPhaseMixtureThermo.C:1432–1442, 1504–1515`, `femtosecondLaserModel.C:1604–1606, 1729–1740`.

## 2.1 Where it runs

| When | Call | Line |
|---|---|---|
| start-up | `liftPhysics` created only if `controlDict` has `enhancedLIFTPhysics` (all four cases do). Each sub-model's data and fields are created only if its sub-dictionary exists. They are then registered, initialised to 0 (`NO_READ`, so a restart starts them at 0) and `AUTO_WRITE`, whether or not the sub-model is enabled | `createFields.H:806–824`; constructor `:354–418` |
| each outer iteration, after the thermal block and the latent-heat iteration, before recoil and `UEqn.H` | `updateAll(T_l, α₁, ρ, U)` → `updatePhaseExplosion`, `updatePlasma`, `updateBreakup` | `compInterFoam.C:1801–1803`, `:853–866` |
| next `mixture.correct()` (start of the next outer iteration or step) | HK flux × (1 + (M − 1) ξ) where ξ > 0.01 | `twoPhaseMixtureThermo.C:1504–1515` |
| `UEqn.H` | total pressure += p_exp (+ p_plasma) | `UEqn.H:19–30` |
| `pEqn.H` | φ_g −= snGrad(p_exp) rAU_f \|S_f\| (and the same for p_plasma) | `pEqn.H:201–212` |
| laser deposition | intensity × max(1 − shielding, 0) in the same cell | `femtosecondLaserModel.C:1729–1740` |
| after the PIMPLE loop | `applyBreakup(α₁, U)`, then α₂ = 1 − α₁ | `compInterFoam.C:1857–1863` |

Because `updateAll` runs after `mixture.correct()` has already been called in that outer iteration, the HK multiplier uses ξ from the previous outer iteration (or the previous step), i.e. it lags by one outer iteration.

## 2.2 All inputs

| Key | Sub-dictionary | Line | Default | 2-D cases | 1-D cases |
|---|---|---|---|---|---|
| `enablePhaseExplosion` | `phaseExplosionCoeffs` | `:73` | false | false | **true** |
| `T_critical` | same | `:47` | 9500 K | 8980 (mesh study), 9500 (axisym.) | 9500 |
| `T_spinodal` | same | `:53` | 0.9 `T_critical` | 8082 / 8550 | 8550 |
| `p_critical` | same | `:59` | 1.2e8 Pa | 1.2e8 | 1.2e8 |
| `tau_explosion` | same | `:65` | 1e-12 s | 1e-12 | 1e-12 |
| `explosionMultiplier` | same, read also by `twoPhaseMixtureThermo.C:1438–1442` | `:69` | 100 | 100 | 100 |
| `enablePlasmaModel` | `plasmaIonizationCoeffs` | `:178` | false | false | **true** |
| `ionizationEnergy` | same | `:144` | 6.82 × 1.602e-19 J | 1.093e-18 | 1.093e-18 |
| `T_ionization` | same | `:150` | 30,000 K | 30,000 | 30,000 |
| `atomicMass` | same | `:168` | 7.95e-26 kg | 7.95e-26 | 7.95e-26 |
| `atomicNumberDensity` | same | `:174` | 5.68e28 m⁻³ | 5.68e28 | 5.68e28 — **read, printed, not used** |
| `enableDropletBreakup` | `dropletBreakupCoeffs` | `:279` | **true** | true | true |
| `We_critical` | same | `:259` | 10 | 10 | 10 |
| `minJetDiameter` | same | `:265` | 1e-7 m | 1e-7 | 1e-7 |
| `maxJetDiameter` | same | `:271` | 1e-5 m | 1e-5 | 1e-5 |
| `breakupTimeCoeff` | same | `:275` | 1 | 1 | 1 |
| `applyAlphaRedistribution` | same | `:283` | false | absent → false | absent → false |
| laser wavelength | `laserProperties` | constructor argument | — | 343e-9 m | — |

Hard-coded constants:
- k_B = 1.38064852e-23 J/K (`:152–157`);
- m_e = 9.10938356e-31 kg (`:158–163`);
- h = 6.62607015e-34 J s (`:441`);
- statistical-weight ratio g = 2 (`:445`);
- exp(10ξ) (`:598`);
- critical density 1.115e27/(λ/1 µm)² m⁻³;
- α thresholds 0.5 (explosion), 0.1 (plasma), 0.01/0.99 (Weber, breakup);
- breakup smoothing 0.01 × indicator, applied for indicator > 0.1.

**No input is checked.** There are two independent critical temperatures: `enhancedLIFTPhysics…T_critical` here, and `phaseChangeCoeffs.Tcritical` for the near-critical closure and explosive boiling ([04](04_phase_change.md), [08](08_explosive_boiling.md)). Nothing ties them together.

## 2.3 `updatePhaseExplosion(T_l, α₁, ρ)` (`:544–627`)

1. Return unless the data exist and are enabled. Zero the three fields.
2. For each cell with T_l > T_spin and α₁ > 0.5:
   - ξ = min((T_l − T_spin)/max(T_c − T_spin, SMALL), 1); indicator = ξ;
   - mass source = min((ρ/τ) e^{10ξ}, ρ/max(Δt, SMALL)), where ρ is the **mixture** density;
   - p_exp = p_crit ξ².
3. Correct the boundary conditions. A global count is made on all ranks (the old master-only reduction deadlocked). Every 100th time step with active cells, log the count, max T, max p_exp and max mass source.

Magnitudes: p_exp ≤ 1.2e8 Pa (at ξ = 1, i.e. T_l ≥ T_c). The HK boost ranges from ×1 at ξ ≤ 0.01 to ×100 at ξ = 1.

## 2.4 `updatePlasma(T_l, ρ, α₁)` (`:629–712`) and `sahaIonization` (`:426–465`)

1. Return unless enabled. Zero the four fields.
2. For each cell with T_l > T_ion and α₁ > 0.1:
   - n = max(ρ/m_a, SMALL), with ρ the mixture density;
   - Saha. With λ² = h²/(2π m_e k_B T):

     K = g λ⁻³ exp(−E_ion/(k_B T))/n

     Solve α_i²/(1 − α_i) = K for

     α_i = (−K + √(K² + 4K))/2, clipped to [0, 1];
   - n_e = α_i n;
   - p_pl = 2 n_e k_B T_l;
   - n_c = 1.115e27/(λ_laser/1 µm)². At 343 nm:

     n_c = 1.115e27/0.343² = 9.48e27 m⁻³;
   - shielding = 1 − exp(−n_e/n_c).
3. Correct the boundary conditions. Log every 100th step.

**The switch at T_ion is a step**, because `sahaIonization` returns 0 below T_ion and the full Saha value above it. Values just above 30,000 K, computed from the code formula:

| T_l [K] | ρ [kg/m³] | α_i | n_e [m⁻³] | p_pl [Pa] | shielding |
|---|---|---|---|---|---|
| 30,000 | 4506 | 0.163 | 9.2e27 | 7.6e9 | 0.62 |
| 30,000 | 100 | 0.678 | 8.5e26 | 7.1e8 | 0.086 |
| 50,000 | 4506 | 0.355 | 2.0e28 | 2.8e10 | 0.88 |

A cell crossing 30,000 K would therefore jump from 0 to 7.6 GPa and 62 % shielding in one step.

## 2.5 `updateBreakup(α₁, U, ρ, T_l)` (`:714–805`) and helpers

1. Return unless enabled (enabled by default).
2. σ from `mixture_.sigma()`.
3. L = 1/(|∇α₁| + SMALL), clipped to [`minJetDiameter`, `maxJetDiameter`] (`:469–508`). The gradient is `fvc::grad` with the case's `grad(alpha.metal)` scheme (cellLimited 1).
4. We = ρ (|U| + SMALL)² L/(σ + SMALL), set to 0 where α₁ ≤ 0.01 or α₁ ≥ 0.99 (`:511–537`). ρ is the mixture density.
5. Zero the indicator, diameter and rate. For each cell:
   - if T_l < T_melt, the rate is 0;
   - else if We > We_c and 0.01 < α₁ < 0.99:
     - indicator = min((We − We_c)/We_c, 1);
     - d = max(L/√We, d_min);
     - rate = 1/max(c_b L/max(|U|, SMALL), SMALL).
6. Log every 100th step.

`applyBreakup` (`:807–851`) returns unless enabled **and** `applyAlphaRedistribution`. If both were true, then in cells with indicator > 0.1 it would move α₁ towards 0.5 by 0.01 × indicator, without a source term, after the pressure solve, and without updating ρ or φ.

**What the diagnostic measures.** In interface cells |∇α| ≫ 1/(100 nm), so L sits at the 100 nm floor. With σ = 1.64 N/m, We > 10 exactly when

|U| > √(10σ/(ρL))

The threshold speeds:

| α₁ | ρ [kg/m³] | threshold |U| [m/s] |
|---|---|---|
| 0.99 | 4461 | 192 |
| 0.5 | 2254 | 270 |
| 0.1 | 452 | 603 |

So the breakup indicator is a speed threshold on interface cells, set by the clip of L rather than by any drop size.

## 2.6 Safeguards

- Mass-source cap ρ/Δt (moot: the field is unused).
- ξ ≤ 1, so p_exp ≤ p_crit.
- α_i clipped to [0, 1].
- SMALL guards in every denominator.
- Global reductions on all ranks (the earlier deadlock is fixed).
- The α redistribution is off by default.

## 2.7 Findings

1. **MODEL.md §10 is wrong that every provided case has phase explosion and plasma off.** Both 1-D columns have them on. They cannot activate there: T_l ≤ max T_e = 6636 K < 8550 K, and the Galilean column has no laser. So no result changes [High]. The fields `explosiveMassSource`, `explosivePressure`, `explosionIndicator`, `ionizationDegree`, `n_electron`, `plasmaPressure` and `plasmaShielding` are written as zeros in those runs. MODEL.md is corrected in the same commit as this section.
2. **`explosiveMassSource` is not used by anything** (grep over `src/` and over the first commit `88e8fa0`). Phase explosion acts only through the HK multiplier (up to ×100) and p_exp. The statement in VERIFICATION §4, USER_GUIDE §4.5 and the case comments, "its mass source caused a numerical runaway", therefore cannot refer to this field in this repository's code. Probably it means the multiplied evaporation flux [UNCERTAIN: those runs predate the repository].
3. **The plasma model switches on as a step** of several GPa and tens of per cent shielding at T_l = 30,000 K (§2.4). It also uses T_l, while Saha ionization is governed by the electron temperature. The shielding acts only on the cell's own deposition. Unused in any case.
4. **The droplet-breakup diagnostic is a speed threshold** (about 190–600 m/s, depending on α), because L is pinned at `minJetDiameter` in resolved interfaces. Its fields should not be read as drop sizes or breakup rates. It still costs one `fvc::grad(α)`, one σ field and four written fields per outer iteration in all four cases.
5. **`atomicNumberDensity` is unused.** The `enablePlasmaModel` line in the 2-D cases carries a copy of the phase-explosion comment ("its mass source caused a numerical runaway"), but the plasma model has no mass source.
6. **Two unrelated critical temperatures** (`T_critical` here: 8980 or 9500 K; `Tcritical` in `phaseChangeCoeffs`: unset). The two 2-D cases also differ from each other (8980 vs 9500 K). This is harmless while the model is off.
7. **The HK multiplier lags by one outer iteration** (§2.1). That only matters if phase explosion is on.

## 2.8 Confidence check

| Claim | Confidence | Why |
|---|---|---|
| §2.1–2.5 match the code | High | read line by line |
| Phase explosion and plasma on in the 1-D cases | High | `controlDict` lines 208 and 218 of both columns |
| ...but never active there | High for the TTM column given the reported peak T_e = 6636 K and T_l ≤ T_e (laser energy enters the electrons only); High for the Galilean column (laser off) | the peak is from VERIFICATION §2, not re-run here |
| `explosiveMassSource` unused | High | grep of the current tree and of the first commit |
| What caused the old 2–6 ps runaway | Low | development runs before the repository; not reproducible here |
| Plasma and breakup magnitudes | High for the arithmetic | from the code formulas with the case constants |
