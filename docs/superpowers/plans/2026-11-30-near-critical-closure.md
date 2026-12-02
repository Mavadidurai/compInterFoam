# Near-Critical Closure (replacing the 10,000 K cap) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Replace the arbitrary 10,000 K cap of the evaporation closures with a model tied to titanium's critical point. Then, behind a gate, add explosive boiling of the superheated glass-side layer into the trapped-vapour pocket, with a real-gas pocket pressure. Measure in 1-D how the launch speed at 332 mJ/cm² changes.

**Architecture:** Every closure formula is written twice:
- in Python (`tools/closures/`, `tools/optics/`), tested with pytest, as the reference;
- in a header-only C++ file (`src/nearCriticalClosure.H`) used by the solver.

Solver changes are opt-in dictionary switches whose defaults reproduce today's results. Each switch is checked by a 1-D column run (`tools/benchmarks/make_threshold.sh`), whose written fields are compared with the Python reference.

**Tech Stack:** OpenFOAM v2406 (C++, `wmake`), Python 3 with numpy and pytest (scratch venv), ParaView-free ASCII field reading (as in `tools/benchmarks/threshold_analyze.py`).

**Spec:** There is no separate spec. The requirements come from:
- `docs/VALIDATION.md` §5.2 (sensitivity table) and §10 step 1;
- `docs/INVESTIGATION_LOG.md` §18–19.

The design decision is recorded below.

## Progress (30 Nov 2026)

| Task | Status | Result |
|---|---|---|
| 1. Optics at 343 nm | **done** (f39d9e6) | the case's n = 1.7283, k = 2.8242 are Johnson & Christy (1974) interpolated to 343 nm; 1 − R = 0.57169, unchanged. Glass index 1.5463 unsourced (±0.09 → −2.8/+1.6 %) |
| 2. Python reference closures | **done** (7c5784f) | `tools/closures/near_critical.py`, 8 tests (13 in the suite) |
| 3. Solver option `saturationModel criticalEndpoint` | **done, reviewed** (94b410c, e68bddd) | solver p_sat equals the reference within 1.5e-7; default path byte-identical (439.2 / 485.7 m/s) |
| 4. Sweep and gate G1 | **done** (0e9be85) | p_c = 0.36 / 0.72 / 1.44 GPa → 269.5 / 405.5 / 561.6 m/s at 1 ns: a 60 % range, about √p_c. **G1 tripped**: sourcing p_c is blocking (VALIDATION §10, item 0) |
| 5. Marking the explosive layer | **done, reviewed** (d5140a4) | flood fill from the glass-side surface over cells above 8,082 K; serial and 4-process runs identical (62,010 cells, 64 marked, 0 differ); default path byte-identical |
| 6. Conversion into pocket vapour | **done, reviewed** (055fbc8, 35aeeb1, a59ec55) | layer converted at rate α ρ / max(τ, Δt), limited by its superheat above T_spin; metal lost by the film equals the converted mass within 1e-6 over a run; defaults byte-identical. Found: with the old pocket, over 98 % of the converted mass is deleted by its saturation cap, so explosive boiling now requires the real-gas pocket (Task 7) |
| 7. Real-gas pocket pressure | **running** | |
| 8. Phase-B sweep, gate G2, documentation | to do | |

Open input needed from outside this work: a sourced critical pressure of titanium (and, for Task 6, a nucleation time).

## Design decision (three approaches)

| Approach | What it does | For | Against |
|---|---|---|---|
| A. Critical-endpoint coexistence curve | p_sat follows a two-point Clausius–Clapeyron curve through (T_b, p_b) and (T_c, p_c); all closures use min(T, T_c); p = p_c above T_c | small, testable, gives the cap a physical meaning (no saturation above T_c) | adds no supercritical drive. With p_c = p_CC(T_c) = 0.719 GPa it equals the "cap at T_c" variant (−17 % launch speed) |
| B. Explosive boiling into the pocket + real-gas pocket | metal in the glass-side layer above T_spin = 0.9 T_c turns into pocket vapour over a nucleation time τ, its latent heat is removed, and the pocket pressure follows a van der Waals equation instead of min(p_sat, ideal gas) | models the mechanism the threshold test pointed to, and reuses the pocket's mass and volume bookkeeping | τ and p_c are unsourced (swept); van der Waals is only qualitative near T_c; parallel flood-fill marking is needed |
| C. Compressible metal with a wide-range equation of state | stress waves and supercritical expansion from first principles | the correct physics (limitations 1 and 4 together) | a new solver; months of work; out of scope |

**Chosen: A, then B behind gate G1. C is out of scope.**
- A comes first because B needs A's p_c and T_c and the same closure header, and A alone removes the "no physical basis" objection.
- B is still needed because A cannot add the push of a supercritical layer.
- The existing `enhancedLIFTPhysics` phase-explosion sub-model is **not** reused:
  - its rate (ρ/τ)·exp(10ξ) and its pressure p_crit·ξ² (p_crit = 120 MPa) have no source;
  - it multiplies the evaporation flux by 100;
  - VERIFICATION §4 records it crashing runs within 2–6 ps.

  It stays as it is, disabled, and enabling it together with the new model is a fatal error.

## Global Constraints

- **Defaults unchanged:** with every new switch at its default, the 1-D base column at 332 mJ/cm² (`sensitivity_sweep.py` variant `base`) gives v_film = 439.2 m/s at 302 ps and 485.7 m/s at 997 ps, to 4 digits.
- **Material constants:**
  - T_b = 3560 K, p_b = 101325 Pa, L = 9.1e6 J/kg, R_s = 174 J/(kg K) (`phaseChangeCoeffs`);
  - T_c = 8980 K (Hobmaier et al. 2026, already in the case);
  - T_spin = 0.9 T_c = 8082 K.
- **p_c of Ti is unsourced.** Until a source is read, use the bracket p_c ∈ {0.359, 0.719, 1.437} GPa, which is {0.5, 1, 2} × p_CC(T_c) = 7.18626e8 Pa. Report the bracket and never a single value.
- **τ (nucleation time) is unsourced:** sweep τ ∈ {0.1, 1, 10} ps.
- **Build:** `source /usr/lib/openfoam/openfoam2406/etc/bashrc && cd src && wmake` (about 1 min). It must build without new warnings.
- **Python tests:** `$VENV/bin/python -m pytest tests -q`, with `VENV=/tmp/claude-0/-home-user/96cdc044-a604-5dc8-84e0-54e7f9f206af/scratchpad/venv` (`pip install pytest` once in Task 1).
- **Branch** `claude/pensive-pascal-t5zugx`. Commit messages end with the session's two trailer lines. No model identifiers in commits or files.
- **Documentation rules** (as in the rest of `docs/`): explicit equations, `[UNCERTAIN]`/`[not checked]` marks, and no literature value quoted unless it was read in the source.

## Review Focus

1. **Restart from a time directory written by the old code.** New fields (`explosiveLayer`, `explosiveMassSource`) are absent there. Expected: they start at zero and the run continues. Test in Task 6.
2. **Parallel runs.** The layer marking crosses processor boundaries. Expected: serial and 4-process runs give identical `explosiveLayer` and pocket mass to 8 digits, as the existing parallel test does for other fields. Test in Task 5.
3. **Both models on** (`enablePhaseExplosion true` and `explosiveBoiling.enabled true`). Expected: FatalError naming both entries. Test in Task 5.
4. **Exactly at T = T_c and at T < T_b.** Expected: p_sat is continuous at T_c, equals p_c from T_c up, and equals the Clausius–Clapeyron value to 1e-12 when p_c = p_CC(T_c). Test in Task 2.
5. **A pocket overfilled by converted metal.** In van der Waals, ρ_v → 1/b makes p diverge. Expected: ρ_v is limited to 0.99/b, a warning is logged once, and no NaN appears. Test in Task 7.

---

### Task 1: Optical constants of Ti at 343 nm (absorbed fluence check)

**Files:**
- Create: `tools/optics/ti_optics.py`, `tests/test_ti_optics.py`
- Modify: `docs/VALIDATION.md` (§5.1, row "Optical constants at 343 nm"), `literature/register.csv` (one row for the source read)

**Interfaces:**
- Produces: `fresnel_R(n: float, k: float, n_glass: float) -> float`; `absorption_coeff(k: float, wavelength: float) -> float` (1/m); `absorbed_fraction(n, k, n_glass) -> float` (= 1 − R).

- [ ] **Step 1: Install pytest and write the regression tests**

```python
def test_case_reflectivity():
    assert abs(fresnel_R(1.7283, 2.8242, 1.5463) - 0.42832) < 1e-5

def test_case_absorption():
    assert abs(absorption_coeff(2.8242, 343e-9) / 1.03469e8 - 1) < 1e-5
```

Run: `$VENV/bin/pip install pytest && $VENV/bin/python -m pytest tests/test_ti_optics.py -q`. Expected: FAIL (module missing).

- [ ] **Step 2: Implement the two formulas** R = ((n − n_g)² + k²)/((n + n_g)² + k²) and α = 4πk/λ, then run again. Expected: 2 passed.
- [ ] **Step 3: Read a measured n, k of Ti at 343 nm in its source.** Johnson & Christy 1974, through the public refractiveindex.info data, interpolated linearly in wavelength. Record the source, the value and the interpolation in `literature/register.csv`. If no source can be read, stop and report it; do not quote a value from memory.
- [ ] **Step 4: Compute R, α and 1 − R with the sourced n, k**, and the change of the absorbed fluence against 0.57168. Write the row in VALIDATION §5.1 with the equation and the numbers. If |Δ(1 − R)| > 3 %, add a sensitivity variant with the sourced R and α to `sensitivity_sweep.py` (Task 4 runs it).
- [ ] **Step 5: Commit** `tools/optics tests/test_ti_optics.py docs/VALIDATION.md literature/register.csv`.

### Task 2: Python reference of the near-critical closures

**Files:**
- Create: `tools/closures/near_critical.py`, `tests/test_near_critical.py`

**Interfaces:**
- Produces:
  - `p_sat_cc(T, L=9.1e6, Rs=174.0, Tb=3560.0, pb=101325.0) -> float`;
  - `p_sat_endpoint(T, Tc, pc, Tb=3560.0, pb=101325.0) -> float`;
  - `latent_heat_watson(T, L_b=9.1e6, Tb=3560.0, Tc=8980.0, n=0.38) -> float` (J/kg, 0 for T ≥ T_c);
  - `vdw_pressure(rho, T, Tc, pc, Rs=174.0) -> float`;
  - `vdw_constants(Tc, pc, Rs=174.0) -> (a, b)`.

  These names are mirrored in Task 3's header.

- [ ] **Step 1: Write the failing tests**

```python
def test_cc_regression():
    assert abs(p_sat_cc(10000) / 1.30164e9 - 1) < 1e-5
    assert abs(p_sat_cc(8980) / 7.18626e8 - 1) < 1e-5

def test_endpoint_through_both_points():
    for pc in (3.59313e8, 7.18626e8, 1.43725e9):
        assert abs(p_sat_endpoint(3560, 8980, pc) / 101325 - 1) < 1e-12
        assert abs(p_sat_endpoint(8980, 8980, pc) / pc - 1) < 1e-12
        assert p_sat_endpoint(12000, 8980, pc) == pc

def test_endpoint_equals_cc_when_pc_is_cc_value():
    for T in (1941, 5000, 8082):
        assert abs(p_sat_endpoint(T, 8980, p_sat_cc(8980)) / p_sat_cc(T) - 1) < 1e-12

def test_endpoint_values():   # p_c = 0.5 and 2 x p_CC(T_c)
    assert abs(p_sat_endpoint(8082, 8980, 3.59313e8) / 1.97883e8 - 1) < 1e-4
    assert abs(p_sat_endpoint(8082, 8980, 1.43725e9) / 7.15369e8 - 1) < 1e-4

def test_watson():
    assert latent_heat_watson(3560) == 9.1e6 and latent_heat_watson(8980) == 0.0

def test_vdw():
    a, b = vdw_constants(8980, 7.18626e8)
    assert abs(b / 2.718e-4 - 1) < 1e-3 and abs(a / 1433 - 1) < 1e-3
    rc = 1 / (3 * b)            # critical density
    assert abs(vdw_pressure(rc, 8980, 8980, 7.18626e8) / 7.18626e8 - 1) < 1e-12
```

- [ ] **Step 2: Run; expect FAIL** (module missing).
- [ ] **Step 3: Implement.**
  - `p_sat_endpoint` = p_b exp[ln(p_c/p_b) (1/T_b − 1/T)/(1/T_b − 1/T_c)] for T < T_c, and p_c for T ≥ T_c.
  - Watson: L(T) = L_b ((T_c − T)/(T_c − T_b))^0.38.
  - van der Waals per unit mass: p = ρR_sT/(1 − bρ) − aρ², with a = 27R_s²T_c²/(64p_c) and b = R_sT_c/(8p_c).
- [ ] **Step 4: Run; expect all passed.** Then commit.

### Task 3: Solver option `saturationModel criticalEndpoint`

**Files:**
- Create: `src/nearCriticalClosure.H` (namespace `Foam::nearCritical`, inline functions with Task 2's names and arguments in SI)
- Modify: `src/twoPhaseMixtureThermo.C`:
  - reading `phaseChangeCoeffs` (around line 594);
  - the `saturationPressure` lambda (lines 1244–1290);
  - `T_eff` (line 1310);
  - the published field `phaseChangeSaturationPressure` (lines 1050–1069).
- Modify: `src/advancedInterfaceCapturing.C:779` (`Tactive`).
- Create: `tools/benchmarks/check_psat_field.py`.

**Interfaces:**
- Consumes: Task 2 (reference values).
- Produces: dictionary entries in `phaseChangeCoeffs`:
  - `saturationModel clausiusClapeyron | criticalEndpoint` (default `clausiusClapeyron`);
  - `Tcritical`, `pcritical` (required with `criticalEndpoint`);
  - `writeSaturationPressure false` (true makes the published field `AUTO_WRITE`).

  Also an accessor `scalar twoPhaseMixtureThermo::closureTemperatureLimit() const`, which returns T_c under `criticalEndpoint` and otherwise `maxPhaseChangeTemperature_`. Line 779 uses it instead of `maxPhysicalTemperature_`, so the evaporation flux, the recoil and the pocket share one limit.

- [ ] **Step 1: Write `check_psat_field.py <case> <Tc> <pc>`.** For every written time and every cell with p_sat > 0, compare `phaseChangeSaturationPressure` with `p_sat_endpoint(min(Tl, Tc))` from Task 2, and exit non-zero if the largest relative error is above 1e-6. Run it on a 1-D column built with `criticalEndpoint` before the solver change. Expected: the solver stops with an unknown-keyword error, or the field is not written (FAIL).
- [ ] **Step 2: Implement the header and the three call sites.**
  - Under `criticalEndpoint`, `maxPhysicalTemperature` is ignored for these closures, with one log line saying so.
  - A `Tcritical` below `Tvap` or a non-positive `pcritical` is a FatalIOError.
- [ ] **Step 3: Build** with `wmake`. Expected: no errors and no new warnings.
- [ ] **Step 4: Solver check.** Build three columns (p_c bracket) at 332 mJ/cm² to 50 ps with `writeSaturationPressure true`, run them, and run `check_psat_field.py` on each. Expected: max relative error < 1e-6 in all three.
- [ ] **Step 5: Regression.** Rerun the `base` variant of `sensitivity_sweep.py` into a fresh directory with the new binary. Expected: 439.2 and 485.7 m/s (Global Constraints).
- [ ] **Step 6: Commit**, then document the option: MODEL.md §5.1 (equation and default) and USER_GUIDE.md (the case-settings table).

### Task 4: Sweep and gate G1

**Files:**
- Modify: `tools/benchmarks/sensitivity_sweep.py` (variants `endpoint_pc0.36`, `endpoint_pc0.72`, `endpoint_pc1.44`, plus Task 1's optics variant if added)
- Modify: `docs/VALIDATION.md` §5.2, `docs/INVESTIGATION_LOG.md` (new §20)
- Create: `figures/validation/data/sensitivity/sensitivity_332mJ_endpoint.csv` and the figure (via `sensitivity_table.py`)

- [ ] **Step 1: Add the variants**, each setting `saturationModel criticalEndpoint; Tcritical 8980; pcritical <value>;` in `phaseChangeCoeffs`.
- [ ] **Step 2: Dry-run every edit** (one match each, as was done for the existing variants), then run the sweep to 1 ns. Expected: `endpoint_pc0.72` equals `Tcap8980` (405.6 m/s at 997 ps) within 0.5 %. This is a consistency check, because both evaluate the same closure at T_c.
- [ ] **Step 3: Gate G1.** Write the range of v(997 ps) over the p_c bracket in VALIDATION §5.2 and the log.
  - If the range is above 20 % of the base, record "p_c must be sourced before the launch speed can be validated" as a blocking item in §10.
  - Continue to Task 5 in either case. G1 decides what is reported, not whether B is built.
- [ ] **Step 4: Commit.**

### Task 5: Marking the explosive layer (Phase B)

**Files:**
- Create: `src/explosiveBoiling.H`, `src/explosiveBoiling.C`
- Modify: `src/Make/files` (add `explosiveBoiling.C`), `src/compInterFoam.C` (construct after `advancedInterfaceCapturing`, update each time step before the phase change)
- Create: `tools/benchmarks/check_explosive_layer.py`

**Interfaces:**
- Consumes: the glass-side surface cells of the pocket (the `glassSide` test in `advancedInterfaceCapturing.C:1171`, made reusable as `bool advancedInterfaceCapturing::isGlassSideSurfaceCell(label) const`).
- Produces: `class explosiveBoiling` with:
  - `explosiveBoiling(const fvMesh&, const dictionary& controlDict)`, reading `explosiveBoiling { enabled false; Tspinodal 8082; tau 1e-12; }` from `controlDict`;
  - `void markLayer(const volScalarField& alpha, const volScalarField& Tl, const advancedInterfaceCapturing&)`;
  - `const volScalarField& layer() const`: 1 in marked cells, written as `explosiveLayer`.

- [ ] **Step 1: Write `check_explosive_layer.py <case>`.** At every write:
  - every marked cell has α > 0.5 and T_l > T_spin;
  - in each column of cells (same r), the marked cells are contiguous and start at the glass-side surface;
  - no marked cell lies below an unmarked metal cell on the glass side.

  Run it on a column before implementation. Expected: FAIL (no field).
- [ ] **Step 2: Implement `markLayer`** as a flood fill. Seeds: glass-side surface cells with α > 0.5 and T_l > T_spin. Grow through face neighbours with α > 0.5 and T_l > T_spin. Synchronise across processor patches (`syncTools::swapFaceList`) and iterate until no cell changes (global `reduce` on the change count).
  - Also add a FatalError when `enhancedLIFTPhysics.phaseExplosionCoeffs.enablePhaseExplosion` and `explosiveBoiling.enabled` are both true.
- [ ] **Step 3: Build, run a 1-D column at 332 mJ/cm² to 20 ps** with `enabled true` and the conversion of Task 6 not yet active. Run the check script. Expected: PASS, and a layer exists while the surface is above 8,082 K.
- [ ] **Step 4: Parallel check.** Give `check_explosive_layer.py` a `--compare <other case>` option that reads both cases' ASCII `explosiveLayer` (the parallel one after `reconstructPar`) and exits non-zero if any cell differs. Run the mesh-study wedge case for 20 time steps serially and on 4 processes, then compare. Expected: 0 differing cells.
- [ ] **Step 5: Check that both models on is rejected:** a case with both switches on stops with the FatalError. Commit.

### Task 6: Conversion of the layer into pocket vapour, with latent heat

**Files:**
- Modify: `src/explosiveBoiling.C` (rate), `src/twoPhaseMixtureThermo.C` (the mass sink adds to `phaseChangeMassFlux`/`phaseChangeVolumetricRate`; the energy sink goes to the T_l equation), `src/advancedInterfaceCapturing.C` (pocket bins add the converted mass and its temperature, like the evaporated mass rate at lines 1248–1290)
- Create: `tools/benchmarks/check_explosive_balance.py`

**Interfaces:**
- Consumes: `layer()` (Task 5); `latent_heat_watson` (header, Task 3).
- Produces:
  - `scalar explosiveBoiling::massRate(label cell) const` = α ρ / τ in marked cells, 0 elsewhere [kg/(m³ s)];
  - a log line each step `explosiveBoiling: t = …  converted = … kg  latent = … J  pocketGain = … kg`;
  - the field `explosiveMassSource`.

- [ ] **Step 1: Write `check_explosive_balance.py <case>`.** From the log lines:
  - |Σ converted − Σ pocketGain| / Σ converted < 1e-6;
  - the latent energy equals Σ L(T_l) ṁ Δt, recomputed from the written fields, within 1 %.

  Expected before implementation: FAIL (no log lines).
- [ ] **Step 2: Implement the rate, the mass coupling and the energy coupling.**
  - Limit ṁ Δt to the metal present in the cell, as the existing evaporation does.
  - For a missing `explosiveMassSource` in the start time, start from zero (Review Focus 1).
- [ ] **Step 3: Build; run 1-D columns at 332 mJ/cm² to 50 ps** for τ = 0.1, 1 and 10 ps. Run the balance check on each. Expected: PASS.
- [ ] **Step 4: Restart check.** Start a column from the 2 ps write of a run made with the Task-3 binary (no explosive fields). Expected: it runs, and the fields start at zero.
- [ ] **Step 5: Commit.**

### Task 7: Real-gas pocket pressure

**Files:**
- Modify: `src/advancedInterfaceCapturing.C` (pocket pressure at lines 1316–1338 and the uniform-mode branch at 1495–1507)
- Create: `tools/benchmarks/check_pocket_eos.py`

**Interfaces:**
- Consumes: `vdw_pressure` and `vdw_constants` (header); `Tcritical`, `pcritical` (Task 3).
- Produces: `confinedVapourPocket { pocketEOS idealSaturated | vanDerWaals; }`. The default `idealSaturated` is today's min(p_sat, m R T / V). The log line `vapourPocket(local)` gains `rho_v(0) = …`.

- [ ] **Step 1: Write `check_pocket_eos.py <case>`.** From the log, recompute p(0) from m_v, V and T_v with `vdw_pressure` (Task 2); max relative error < 1e-6. In the same run, assert that no NaN or Inf appears in the log or the fields. Expected before implementation: FAIL.
- [ ] **Step 2: Implement.** Limit ρ_v = m_v/V_b to 0.99/b, with one warning per run when the limit acts (Review Focus 5). With `vanDerWaals`, the saturation clamp min(p_sat, ·) is not applied.
- [ ] **Step 3: Build; run a 1-D column** with explosive boiling (τ = 1 ps) and `vanDerWaals` to 100 ps. Run the check. Expected: PASS.
- [ ] **Step 4: Overfill check.** Run with h₀ = 0.3 nm and τ = 0.1 ps, the most crowded pocket of the brackets. Expected: the limiter warning appears and there is no NaN.
- [ ] **Step 5: Commit.**

### Task 8: Phase-B sweep, gate G2 and documentation

**Files:**
- Modify: `tools/benchmarks/sensitivity_sweep.py` (variants `pe_tau{0.1,1,10}ps_pc{0.36,0.72,1.44}`: explosive boiling plus `vanDerWaals` plus `criticalEndpoint`, 9 runs)
- Modify: `docs/MODEL.md` (new section: explosive boiling and the pocket equation of state), `docs/VALIDATION.md` (§5.2, §6 phase-explosion row, §10), `docs/INVESTIGATION_LOG.md` (§21), `docs/USER_GUIDE.md` (switches), `README.md` (limitations 4 and 6)
- Create: `figures/validation/data/sensitivity/sensitivity_332mJ_explosive.csv` and its figure

- [ ] **Step 1: Run the 9 variants to 1 ns** and tabulate them with `sensitivity_table.py`.
- [ ] **Step 2: Rerun the threshold sweep** (`run_threshold.sh`, 50–200 mJ/cm²) for the middle variant (τ = 1 ps, p_c = 0.719 GPa). Record where the launch onset moves relative to 92 mJ/cm².
- [ ] **Step 3: Gate G2.** Write in VALIDATION §10 whether the launch speed's spread over (τ, p_c) is smaller than the old cap's (−17 % to +52 %).
  - If it is: the near-critical model becomes the recommended setting, and the next step is sourcing τ and p_c.
  - If it is not: the launch speed stays unvalidatable at this fluence, and the case for approach C (compressible metal) is written down.
- [ ] **Step 4: Documentation**, with equations, the brackets and their `[UNCERTAIN]` marks. Commit and push. Open or update the PR.
