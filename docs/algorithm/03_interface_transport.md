# 3. Interface transport (volume of fluid, MULES, compression)

Source at commit `4fbae97`. Files:
- `src/compressibleAlphaEqnSubCycle.H` (sub-cycling, mixture density);
- `src/alphaEqn.H` (578 lines, the α equation);
- `src/alphaSuSp.H` (phase-change source terms).

Inputs: `alphaControls` in `system/fvSolution`. Equations: [MODEL.md §7.1](../MODEL.md).

## What it computes

The metal volume fraction α (α₂ = 1 − α for the gas). It is transported with the flow plus an interface-compression flux, minus the metal lost to phase change:

∂α/∂t + ∇·(φ α) + ∇·(φ_r α(1 − α)) = S_p α + S_u

- **φ_r = c_α |φ/S_f| n̂_f:** the compression flux.
- **S_p, S_u:** the linearised phase-change sources.

It is solved explicitly with OpenFOAM's MULES limiter, which keeps 0 ≤ α ≤ 1 without diffusing the interface. It also gives the metal volume flux αφ (`alphaPhi10`), which the two-temperature model uses to move the temperatures with the metal.

## Algorithm

**Sub-cycling** (`compressibleAlphaEqnSubCycle.H`), once per PIMPLE outer iteration:
1. Split the step into `nAlphaSubCycles` sub-steps (from `fvSolution`). It is not tied to the electron sub-cycles (`:3–8`).
2. For each sub-step (`:56–80`):
   - with advanced capturing, refresh the interface data (`pInterfaceCapturing->correct()`);
   - clip α to [0, 1] and set α₂ = 1 − α;
   - solve `alphaEqn.H`;
   - accumulate the sub-step fluxes αφ and ρφ, weighted by Δt_sub/Δt.
3. After the sub-cycles, set the mixture density ρ = α ρ₁ + (1 − α) ρ₂ **once**. Updating it inside the sub-cycles stored an intermediate ρ as the old time, and gave a moving film a false pressure −ρU² (`alphaEqn.H:557–563`, fix in [VERIFICATION.md §4](../VERIFICATION.md)).

**One α solve** (`alphaEqn.H`):
1. **Controls of this call** (`:9–126`). The limiter `compressionLimiter` (≥ a small floor) and the time scheme: Euler or Crank–Nicolson weighting `cnCoeff` = 1/(1 + `ocCoeff`) for φ_CN (`:33–79`). On femtosecond steps the isotropic and shear compression parts are switched off for that call only (`:113–126`).
2. **Compression velocity** (`:80–196`):

   φ_c = c_α |φ|/|S_f|, limited to `compressionLimiter` |φ|/|S_f|

   - Optional isotropic (`icAlpha`) and shear (`scAlpha`) parts.
   - Optional additional limiter (`:150–175`).
   - The mesh-study case uses `cAlpha 2` and `compressionLimiter 0.5`, so the effective coefficient is min(2, 0.5) = 0.5.
3. **Interface band** (`compressionInterfaceBand`, on by default, `:197–253`). Compression acts only on faces next to a cell where α crosses 0.5, the same band as the surface tension. Elsewhere α(1 − α) > 0 from round-off would be sharpened into growing dips.
4. **Normal at the current interface:** φ_r = φ_c n̂_f, with n̂_f from the mixture's interface properties, recomputed at every α update (`:256–262`). It used to be built once at start-up, so a moving film was never re-sharpened.
5. **Bounded form** (`stockCompressionFlux`, on by default, `:264–279`). α is transported with φ_CN only, and the bounded term α(1 − α)φ_r is added to the high-order flux. The older form added φ_r to the transport flux, drove α up to 2.7 and lost 9 % of a drop's metal in 12 ns.
6. **Phase-change sources** (`alphaSuSp.H`). For each cell, from the mixture's `dgdt` (phase change, [04_phase_change.md](04_phase_change.md)) minus the compressibility part `dgdtComp`:
   - **Evaporation** (rate > 0): S_p −= rate/max(α, 1e-4). This is implicit, so α cannot go below 0.
   - **Condensation** (rate < 0): S_p += rate/max(1 − α, 1e-4) and S_u −= that. Bounded as α → 1.
   - **Explosive boiling**, when active: the conversion rate enters S_u explicitly (S_u −= ṁ/ρ₁) and is taken out of `dgdt` ([08_explosive_boiling.md](08_explosive_boiling.md)).
   - An optional ±`sourceMaxMag` clip.
7. **MULES** (`:282–532`).
   - **Predictor with `MULESCorr`** (skipped on femtosecond steps, `:283–330`): an implicit upwind α equation with the sources.
   - Then `nAlphaCorr` corrections (`:405–520`). Each one:
     - builds the high-order flux, `fvc::flux(φ_CN, α, "div(phi,alpha)") + fvc::flux(−fvc::flux(−φ_r, α₂), α)`;
     - with `MULESCorr`, applies `MULES::correct` to the difference from the upwind flux;
     - otherwise calls `MULES::explicitSolve(geometricOneField(), α, φ_α, αφ, S_p, S_u + divU·min(α, 1), oneField(), zeroField())`, with φ_α = φ_CN in the bounded form. Without a velocity divergence the source is S_u alone (`:488–515`).
   - Optional reuse of the previous step's correction (`alphaApplyPrevCorr`, `:353–360`, `:530–545`).
8. **Clip** α to [0, 1] (`:519`). Then set αφ (`alphaPhi10`) and the mass flux ρφ = αφ(ρ₁ − ρ₂) + φρ₂.

## Notes

- **The explicit MULES solve divides the explicit source by (1/Δt − S_p).** So a cell with a strong implicit sink removes slightly less than S_u Δt. This is why the explosive-boiling metal balance is checked from the change of Σαρ₁V and not from the source (`check_explosive_balance.py`).
- **Tests** ([VERIFICATION.md §2.3](../VERIFICATION.md)):
  - metal volume of a static drop conserved to below 1e-6, and of an oscillating drop to 3e-5–5e-5 over 12 ns;
  - a moving film keeps its α profile;
  - the compression re-sharpens a 40 nm smeared layer (19 against 26 partly filled cells with and without `cAlpha`);
  - drop impact over 6 ns: metal change −7e-6 on 5.5 nm cells, −8e-5 on 11 nm cells and −8e-4 on the 49 × 15 nm cells of mesh C ([VERIFICATION.md §2.5](../VERIFICATION.md)).
- **Settings not re-tuned** since the compression was corrected: `cAlpha 2`, `compressionLimiter 0.5` and the band ([VERIFICATION.md §5](../VERIFICATION.md), open point 3).
