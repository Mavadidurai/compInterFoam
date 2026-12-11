# 8. Explosive boiling (layer marking, conversion, latent heat)

Source at commit `4fbae97`. Files:
- `src/explosiveBoiling.C` (563 lines) and `src/explosiveBoiling.H`;
- couplings in `src/twoPhaseMixtureThermo.C` (`addExplosiveBoiling()`), `src/alphaSuSp.H`, `src/advancedInterfaceCapturing.C` (pocket) and `src/compInterFoam.C` (calls, latent-heat iteration).

Inputs:
- `explosiveBoiling { enabled; Tspinodal; tau; }` in `system/controlDict`;
- it requires `phaseChangeCoeffs { saturationModel criticalEndpoint; Tcritical; pcritical; phaseChangeVolumeSource false; }` and `confinedVapourPocket { enabled true; pocketEOS vanDerWaals; }`.

Plan and reviews: [../superpowers/plans/2026-11-30-near-critical-closure.md](../superpowers/plans/2026-11-30-near-critical-closure.md), Tasks 5–7. **Off by default, and not used for any reported result.**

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
   - **Pocket:** each bin receives Σ ṁ V of its marked cells, with their temperature, and is counted as `pocketGain`.
   - **Latent-heat iteration** (`compInterFoam.C:1758–1795`, final outer iteration). L depends on the new T_l, so `mixture.correct()` and the lattice solve are repeated. It stops when the latent power changes by less than `latentTolerance` (1e-4), or after `latentCorrectors` (20) repeats.

4. **End of step** (`report()`, `:470–563`). One balance line per step:
   - converted mass Σ ṁ V Δt;
   - pocket gain;
   - metal-side loss = start mass − final mass + the nominal other α sources;
   - latent energy, number of marked cells and seeds, and cells cooled below T_spin.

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
