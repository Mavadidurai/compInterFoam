# Sensitivity of the 1-D launch: data

`sensitivity_332mJ.csv` is written by `tools/benchmarks/sensitivity_table.py` from the runs of `tools/benchmarks/sensitivity_sweep.py`. Each run is one 1-D column at the beam centre with the mesh-study case's physics and numerics (`make_threshold.sh`) and one input changed (the `changed` column), run to 1 ns at 332 mJ/cm² before the glass unless stated.

Columns:

| Column | Meaning |
|---|---|
| `v_0.3ns_ms`, `v_1ns_ms` | α-weighted speed of the donor film away from the glass at the writes nearest 0.3 and 1 ns (302 and 997 ps) |
| `dv_1ns_pct` | change of `v_1ns_ms` against the base |
| `Tl_surf_max_K` | largest lattice temperature at the glass-side probe |
| `evaporated_1ns` | fraction of the film's metal evaporated by 1 ns |

Figure: `figures/validation/sensitivity_332mJ.png`. Discussion: [docs/VALIDATION.md §5.2](../../../../docs/VALIDATION.md#52-how-much-do-the-input-errors-matter).
