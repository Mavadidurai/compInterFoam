# 6. Trapped-vapour pocket (ideal-saturated and van der Waals)

Source at commit `4fbae97`. File: `src/advancedInterfaceCapturing.C`, the block `confinedVapourPocket` inside `calculateRecoilPressure()` (about `:1155–1830`). Helpers:
- `updateGlassSideSurface()` and `isGlassSideSurfaceCell()` (`:593–629`);
- the van der Waals formulas in `src/nearCriticalClosure.H`.

Inputs: `advancedInterfaceCapturing.confinedVapourPocket` in `system/controlDict`. Equations: [MODEL.md §6](../MODEL.md). Checks: `tools/benchmarks/check_pocket_eos.py`.

## What it computes

In the experiment the film's laser-side surface is bonded to the glass, so the vapour formed there cannot escape. It fills a thin gap that opens as the film moves, and pushes the film away from the glass. The model represents the glass as gas, so this pocket is a sub-model.

**One radial bin per ring** (`mode local`, the case setting). Each bin tracks:
- the vapour mass m_b;
- the gap opening d_b;
- the vapour temperature T_b.

Its pressure is applied to the glass-side surface cells of that ring.

The gap volume is

V_b = A_b (h₀ + max(d_b, 0)) + m_b/ρ_metal

- A_b is the glass-side surface area of the ring.
- h₀ = `minThickness` (1 nm).
- The last term is the volume vacated by the metal that became vapour.

The pressure is one of two equations of state (`pocketEOS`):
- **`idealSaturated`** (default): p_b = min(⟨p_sat⟩_b, m_b R_s T_b/V_b). Vapour above saturation condenses: the bin mass is reset to p_sat V_b/(R_s T_b).
- **`vanDerWaals`**: p_b = ρ R_s T_b/(1 − bρ) − aρ², with ρ = min(m_b/V_b, 0.99/b),
  - a = 27 R_s² T_c²/(64 p_c), b = R_s T_c/(8 p_c);
  - no saturation cap and no mass reset.

## Algorithm

Per call (and once per time step for the accumulations, flag `newStep`):

1. **Settings and checks** (`:1157–1262`):
   - `minThickness`, `filmMinHeight` (only metal above it is the donor film), `metalDensity`, `mode`, `binWidth`, `maxRadius`, `pocketEOS`;
   - with `vanDerWaals`: T_c and p_c from `phaseChangeCoeffs` (fatal if missing) and the density limit 0.99/b;
   - a restart written in local mode cannot continue in uniform mode.
2. **Radius and bins.** r = |x − (x·d̂)d̂|, the distance from the axis along `confinedVapourDirection` (default y), through the origin. Bin index ⌊r/Δr⌋ for r < `maxRadius`; cells beyond belong to no bin.
3. **Glass-side surface cells** (`isGlassSideSurfaceCell()`): metal below and gas above along d̂, from the gradient of α. Both the metal-side and gas-side cell of the surface are included, so the area A_b is complete.
4. **Accumulate per bin** (`:1270–1300`, reduced over processors with `listCombineReduce`):
   - the film's momentum and mass along −d̂, from cells with α > 0.5 above `filmMinHeight`, giving ⟨u⟩_b;
   - A_b, the evaporated mass rate ṁ_b from the glass-side cells, and the ṁ-weighted temperature and saturation pressure;
   - the explosive-boiling mass rate of the bin, when on ([08_explosive_boiling.md](08_explosive_boiling.md)).
5. **Advance the bins, once per step** (`:1497–1510`):

   m_b += ṁ_b Δt,  d_b += ⟨u⟩_b Δt,  T_b = Σ(ṁT)/Σṁ (only if mass came in)
6. **Pressure of each bin** (`:1511–1560`):
   - V_b from the formula above;
   - `idealSaturated`: p = min(⟨p_sat⟩, m R_s T/V), with the mass reset when the ideal value exceeds saturation;
   - `vanDerWaals`: p from `nearCritical::vdw_pressure` at ρ limited to 0.99/b. A warning is given once per run when the limit acts;
   - optional clamp at `recoilMax`.
7. **Apply** (`:1572–1584`). On each glass-side cell with α ≥ `metalAlphaCutoff` in bin b, recoil = max(recoil, p_b).
8. **Log and state** (`:1585–1700`).
   - Pressure at a few radii, total mass, opening and active radius.
   - With van der Waals, one line per step (`vapourPocketEOS`) with m_b, V_b, T_b and the inflow, for `check_pocket_eos.py`.
   - The bin state (mass, opening, T, mode, bin width) is written to `uniform/vapourPocket` for restarts.
9. **`mode uniform`** (`:1700–1830`): the same steps with one 0-D pocket for the whole spot.

## Notes

- **The ideal-saturated pocket removes vapour above saturation.** With explosive boiling on, it deleted over 98 % of the converted mass, so explosive boiling requires `vanDerWaals` (fatal error otherwise).
- **Van der Waals cannot hold liquid-density matter.** Its largest density 1/b is 3,679 kg/m³ for p_c = 0.72 GPa, below liquid titanium (4,506 kg/m³). As converted mass fills the pocket, m_b/V_b tends to ρ_metal. The limiter then acts, and the pressure is set by the fixed 0.99 factor, not by physics: 0.5–0.7 TPa in a 1-D column at 332 mJ/cm².
  - This is a known limitation of phase B of the near-critical plan.
  - Making the factor a dictionary entry (`vdwDensityLimit`), to test how strongly the result depends on it, is part of the plan's Task 8, which is not done yet ([../superpowers/plans/2026-11-30-near-critical-closure.md](../superpowers/plans/2026-11-30-near-critical-closure.md)).
- **Assumptions not varied** (except h₀):
  - no sideways vapour flow between rings;
  - no cooling of the vapour by the glass;
  - the initial gap h₀.

  In the 1-D sweep, h₀ = 10 nm instead of 1 nm lowered the launch speed by 16 %; 0.3–3 nm changed it by at most 2 % ([VALIDATION.md §5.2](../VALIDATION.md)).
- **Tests:**
  - **force budget:** the logged pocket and recoil force closes to 0.96–0.98 of the film momentum change ([VERIFICATION.md §2.2](../VERIFICATION.md)). That is after fix 9, which stopped the pocket from also acting on the receiver's top surface;
  - **`check_pocket_eos.py`:** van der Waals pressure within 3.8e-13 of the reference; the pocket retains its mass within 1.5e-12; restart differences bounded at 1e-7.
