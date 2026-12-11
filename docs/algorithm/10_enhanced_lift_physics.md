# 10. Older optional sub-models (phase explosion, plasma, droplet breakup)

Source at commit `4fbae97`. Files: `src/enhancedLIFTPhysics.C` (867 lines) and `src/enhancedLIFTPhysics.H`. Inputs: `enhancedLIFTPhysics { phaseExplosionCoeffs; plasmaCoeffs; breakupCoeffs; }` in `system/controlDict`. Background: [MODEL.md §10](../MODEL.md).

**None of these sub-models affects any reported result.** In the mesh-study case:
- phase explosion and plasma are off;
- droplet breakup is on, but only as a diagnostic: it writes fields and does not change α, because `applyAlphaRedistribution` is false, its default.

They are documented here so a reader knows what the code would do if they were switched on. **None of their constants has a source, and none has been verified.**

## Phase explosion (`enablePhaseExplosion`, off)

`updatePhaseExplosion()` (`:544–627`), called from `updateAll()` in each PIMPLE iteration. For every cell with T > T_spin and α > 0.5:
1. ξ = min((T − T_spin)/(T_c − T_spin), 1); `explosionIndicator` = ξ.
2. **Mass source** = min((ρ/τ_exp) exp(10ξ), ρ/Δt) [kg/(m³ s)]. The factor 10 has no source; τ_exp = `tau_explosion`, default 1 ps.
3. **Pressure** p_exp = p_crit ξ², with p_crit = `p_critical`, default 120 MPa, no source. It is added to the predictor's total pressure (`UEqn.H:18–30`) and to the corrector's face force (`pEqn.H:198–212`).
4. **Evaporation boost:** in cells with ξ > 0.01, the Hertz–Knudsen flux of [04_phase_change.md](04_phase_change.md) is multiplied by 1 + (`explosionMultiplier` − 1) ξ, default 100 (`twoPhaseMixtureThermo.C`).

With the physical laser inputs this model made runs fail within 2–6 ps, traced to its mass source ([VERIFICATION.md §4](../VERIFICATION.md)). It is replaced by [08_explosive_boiling.md](08_explosive_boiling.md), and the two cannot be enabled together.

## Plasma (`enablePlasmaModel`, off)

`updatePlasma()` (`:629–712`). For cells with T > `T_ionization` (default 30,000 K) and α > 0.1:
1. **Number density** n = ρ/m_atom. Ionization degree from a Saha equation (`sahaIonization()`, `:426–467`), with ionization energy 6.82 eV.
2. **Electron density** n_e = α_ion n. **Plasma pressure** p = 2 n_e k_B T, added to the momentum like the explosion pressure.
3. **Shielding** = 1 − exp(−n_e/n_c), with the critical density n_c = 1.115e27/(λ/1 µm)² m⁻³ (9.5e27 m⁻³ at 343 nm). The laser model multiplies its intensity by 1 − shielding ([01_laser.md](01_laser.md)).

## Droplet breakup (`enableDropletBreakup true`, diagnostics only)

`updateBreakup()` (`:714–805`) and `calculateWeberNumber()` (`:511–542`):
1. **Characteristic length** of the metal from the α gradient (`calculateCharacteristicLength()`, `:469–509`). **Weber number** We = ρ |U|² L/σ.
2. **Breakup indicator** where We exceeds `We_critical` (default 10), with a breakup rate set by `breakupTimeCoeff`. Fields `WeberNumber`, `breakupIndicator`, `dropletDiameter` and `breakupRate` are written.
3. **`applyBreakup()`** (`:807–851`, called after the PIMPLE loop) returns at once unless `applyAlphaRedistribution` is true. If it were on, it would move α towards 0.5 by 0.01 × indicator per step. That creates or destroys metal without a source term, which is why it is off.
