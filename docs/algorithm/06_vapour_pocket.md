# 6. Trapped-vapour pocket (ideal-saturated and van der Waals)

Source at commit `4fbae97`. File: `src/advancedInterfaceCapturing.C`, the block `confinedVapourPocket` inside `calculateRecoilPressure()` (`:1161–1920`). Only the two 2-D cases enable it; the 1-D columns have no `confinedVapourPocket` dictionary, so no pocket. Helpers:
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

1. **Settings and checks** (`:1161–1263`):
   - `minThickness`, `filmMinHeight` (only metal above it is the donor film), `metalDensity`, `mode`, `binWidth`, `maxRadius`, `pocketEOS`;
   - with `vanDerWaals`: T_c and p_c from `phaseChangeCoeffs` (fatal if missing) and the density limit 0.99/b;
   - a restart written in local mode cannot continue in uniform mode.
2. **Radius and bins.** r = |x − (x·d̂)d̂|, the distance from the axis along `confinedVapourDirection` (default y), through the origin. Bin index ⌊r/Δr⌋ for r < `maxRadius`; cells beyond belong to no bin.
3. **Glass-side surface cells** (`isGlassSideSurfaceCell()`): metal below and gas above along d̂, from the gradient of α. Both the metal-side and gas-side cell of the surface are included, so the area A_b is complete.
4. **Accumulate per bin** (`:1394–1471`, reduced over processors with `listCombineReduce`):
   - the film's momentum and mass along −d̂, from cells with α > 0.5 above `filmMinHeight`, giving ⟨u⟩_b;
   - A_b = Σ|∇α|V over the glass-side cells, the evaporated mass rate ṁ_b = Σ max(dgdt, 0) ρ_metal V over the same cells, and the ṁ-weighted temperature and saturation pressure;
   - the explosive-boiling mass rate of the bin, when on ([08_explosive_boiling.md](08_explosive_boiling.md)).
5. **Advance the bins, once per step** (`:1473–1508`):

   m_b += ṁ_b Δt,  d_b += ⟨u⟩_b Δt,  T_b = Σ(ṁT)/Σṁ (only if mass came in)
6. **Pressure of each bin** (`:1509–1563`):
   - V_b from the formula above;
   - `idealSaturated`: p = min(⟨p_sat⟩, m R_s T/V), with the mass reset when the ideal value exceeds saturation. Both only while the bin is evaporating; otherwise p = m R_s T/V;
   - `vanDerWaals`: p from `nearCritical::vdw_pressure` at ρ limited to 0.99/b. A warning is given once per run when the limit acts;
   - optional clamp at `recoilMax`.
7. **Apply** (`:1574–1588`). On each glass-side cell with α ≥ `metalAlphaCutoff` in bin b, recoil = max(recoil, p_b).
8. **Log and state** (`:1590–1690`).
   - Pressure at a few radii, total mass, opening and active radius.
   - With van der Waals, one line per step (`vapourPocketEOS`) with m_b, V_b, T_b and the inflow, for `check_pocket_eos.py`.
   - The bin state (mass, opening, T, mode, bin width) is written to `uniform/vapourPocket` for restarts.
9. **`mode uniform`** (`:1692–1918`): one 0-D pocket for the whole spot. It is **not** the same as one bin: no mass reset (the pressure is capped by ⟨p_sat⟩ but the mass is kept), and it **overwrites** the recoil on glass-side cells inside r_P instead of taking the maximum (Part 2 §2.5).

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

---

# Part 2: implementation in full

Source read at the current branch head, `src/advancedInterfaceCapturing.C`. The recoil part of the same function, and the call sites, are in [05 Part 2](05_recoil.md).

## 2.1 All inputs (`advancedInterfaceCapturing.confinedVapourPocket`)

| Key | Read at | Default | 2-D cases | Note |
|---|---|---|---|---|
| `enabled` | `:1164` | false | true | 1-D cases: no dictionary, so off |
| `mode` | `:1169`, `:1326` | `uniform` | `local` | a run restarted from a local state must stay local (fatal) |
| `minThickness` h₀ | `:1180` | 1e-9 m | 1e-9 | |
| `filmMinHeight` | `:1184`, `updateGlassSideSurface()` | −`GREAT` | 9e-6 m | only metal above it is the donor film |
| `metalDensity` | `:1186` | **4515** | 4506 (mesh study), **4515** (axisymmetric) | vacated-volume term m/ρ; the mixture uses 4506 |
| `pocketEOS` | `:1202–1212` | `idealSaturated` | not set | fatal if unknown |
| `binWidth` Δr | `:1346` | 1e-7 m | 1e-7 | local mode |
| `maxRadius` | `:1347` | 1e-5 m | 1e-5 | local mode; N_b = max(1, ⌊r_max/Δr + 0.5⌋) = 100 |
| `confinedVapourDirection` d̂ (one level up) | `:597`, `:796` | (0 1 0) | (0 1 0) | normalised |
| `phaseChangeCoeffs.Tcritical`, `.pcritical` | `:1212–1213` | — | not set | required with `vanDerWaals` (fatal) |

Also used: R_s (mixture), `clampRecoil`/`recoilMax` (applied to the bin pressure only when `clampRecoil` is on: off), `metalAlphaCutoff` (0.01), `massRateEps` (uniform mode), the fields U, dgdt, ρ_metal(p, T), `explosiveVolumetricRate`, `explosiveBoilingMassSource`, `phaseChangeSaturationPressure`.

## 2.2 Restart state

- Read in the constructor (`:176–200`) from `<startTime>/uniform/vapourPocket` if present: `mass`, `displacement`, `radius`, `vapourTemperature` (uniform); `binMass`, `binDisplacement`, `binVapourTemperature`, `mode`, `binWidth` (local).
- Local mode checks at `:1352–1374`: a saved state with another mode, another `binWidth` (relative 1e-9) or another bin count is a fatal error. Empty lists are sized to N_b with zeros.
- Written (`:1663–1691` local, `:1895–1917` uniform) only on a real write step (`writeTime()` and not inside a sub-cycle), in ASCII, on every call of that step so the last state of the step is stored.
- `pocketTime_` (the time of the last update) is not saved; it starts at the current time, so the first step after a restart adds Δt of inflow, as it should.

## 2.3 Local mode, step by step

1. **Helpers** (`:1261–1325`):
   - `updateGlassSideSurface()`: ∇α with `grad(alphaConfinedVapour)` (absent from the cases' `fvSchemes`, so `default Gauss linear`, unlimited);
   - evaporated mass rate of a cell = max(dgdt − r_explosive, 0) ρ_metal V [kg/s] (the same rate that removes metal from α);
   - converted mass rate = S_explosive V;
   - radius r = |x − (x·d̂)d̂|, the distance from the axis through the origin;
   - bin(x) = min(N_b − 1, ⌊r/Δr⌋) for r < `maxRadius`, else −1.
2. **Accumulate** over all cells (`:1394–1437`):
   - film velocity: cells with α > 0.5 and x·d̂ > `filmMinHeight` add α V (−u·d̂) and α V;
   - glass-side cells (∇α·d̂ < 0, above `filmMinHeight`) add: area |∇α|V; ṁ; T ṁ (T = max(T_l, 1)); p_sat ṁ (p_sat from the published field, or j√(2πR_sT)/β if the field is missing);
   - cells beyond `maxRadius` are counted only for the van der Waals log;
   - with explosive boiling: every converting cell adds its converted mass rate and its T to its bin (`:1438–1458`).
3. **Reduce** all bin lists over processors (`:1457–1471`).
4. **New step?** (`:1473–1480`): t > t_last (1 + 1e-12). If so, Δt_step = t − t_last and t_last = t. Inside the α sub-cycles the time is the sub-cycle time, so the inflow is added in pieces of Δt/n that sum to Δt; later calls in the same step add nothing.
5. **Per bin** (`:1499–1564`):
   - new step: m_b += ṁ_b Δt_step; d_b += (Σ α V (−u·d̂)/Σ α V) Δt_step; explosive gain += ṁ_exp,b Δt_step;
   - T_b = Σ T ṁ/Σ ṁ when Σ ṁ > 0, else the stored value (the vapour does not cool);
   - skip (p_b = 0) if A_b ≤ `VSMALL`, m_b ≤ 0 or T_b ≤ 0;
   - V_b = A_b (h₀ + max(d_b, 0)) + m_b/ρ_metal;
   - `vanDerWaals`: ρ = m_b/V_b, limited to 0.99/b (warning once per run); p_b = vdw(ρ, T_b);
   - `idealSaturated`: p_ideal = m_b R_s T_b/V_b; if the bin is evaporating now: p_b = min(⟨p_sat⟩_b, p_ideal), and on a new step with p_ideal > ⟨p_sat⟩_b the mass is reset to ⟨p_sat⟩_b V_b/(R_s T_b); else p_b = p_ideal;
   - optional clamp; totals.
6. **Active radius** = outer edge of the last bin with p_b > 0.01 max p (`:1565–1568`).
7. **Apply** (`:1574–1588`): every cell in a bin, glass-side, with α ≥ `metalAlphaCutoff`: recoil = max(recoil, p_b).
8. **Log** every 20th step or in verbose mode, with a van der Waals record line (`:1590–1662`). **State** on write steps.

## 2.4 How the pressure reaches the film

`UEqn.H:146–151` and `pEqn.H:195`: the face force p_f (∂α/∂n) |S_f|, with p_f = `localMax`(p_owner, p_neighbour). The metal-side and gas-side cells of the glass-side surface both carry p_b, so the force summed across the surface is p_b times the area (the comment at `:1157–1158` reports the momentum balance 1.00).

## 2.5 Uniform mode, differences from local mode

1. Pass 1 (`:1694–1725`): total evaporated rate over glass-side cells with j > `massRateEps`, plus the converted rate; the evaporating radius r_evap; r_P = max(stored radius, r_evap).
2. Pass 2 (`:1727–1779`): over cells with r ≤ r_P: film velocity, glass-side area, ṁ-weighted T and p_sat.
3. New step: m += ṁ Δt; d += ⟨u⟩ Δt; radius = r_P.
4. p = min(⟨p_sat⟩, p_ideal) while evaporating, else p_ideal; **no mass reset**. Or van der Waals.
5. Every glass-side cell with α ≥ cutoff and r ≤ r_P: recoil = p (**assignment, not max**).

The cases use local mode, so these differences do not affect the reported results.

## 2.6 Findings

1. **Any cell with ∇α·d̂ < 0 above `filmMinHeight` counts as glass-side surface, and gets the full bin pressure.** The test has no α = 0.5-crossing or neighbour condition, unlike the phase-change area density and the compression band, whose comments describe bulk α dips (0.96–0.99) inside the film. Through the face force (§2.4), a dip whose lower neighbour has ∇α·d̂ < 0 receives p_b Δα on that face, with no opposing face force above it. Example: a cell at α = 0.97 between two cells at 1.0, under a 1 GPa pocket: the force on that face is 0.03 × 1 GPa = 30 MPa times the face area, pushing away from the glass. These cells also add a small |∇α|V to A_b. The size of this in the runs is not known [UNCERTAIN: depends on how many dips exist; not measured]. A force-balance check would not catch it, because it is part of the logged pocket force.
2. **`metalDensity` differs between the two 2-D cases** (4506 and 4515), and the code default is 4515 while the mixture uses 4506. The term m_b/ρ is small next to A_b h₀ early on, so the effect is likely small [UNCERTAIN].
3. **Uniform mode keeps vapour above saturation and overwrites the recoil** (§2.5). Not used by the cases; it would differ from a one-bin local run.
4. **The vapour temperature is the ṁ-weighted lattice temperature, unlimited, and it does not cool** after evaporation stops. As stated in Part 1 (no cooling by the glass).
5. **The film velocity per bin uses only cells with α > 0.5 above `filmMinHeight`**; a bin whose film has broken up (no such cells) stops growing its gap (velocity 0), while its stored mass keeps its pressure.

## 2.7 Confidence check

| Claim | Confidence | Why |
|---|---|---|
| §2.1–2.5 match the code | High | read line by line |
| Finding 1: the code allows it | High | `isGlassSideSurfaceCell` (`:607–629`) and `UEqn.H:146–151` read directly |
| Finding 1: it matters in the runs | Low | depends on the dips present; not measured, OpenFOAM is not installed here |
| Sub-cycle inflow pieces sum to Δt | Medium | from the `newStep` logic and OpenFOAM's sub-cycle time stepping |
