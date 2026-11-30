# Drop impact on a rigid wall: data

One CSV per case, written by `tools/benchmarks/impact_analyze.py` (columns explained in its docstring). Cases built by `tools/benchmarks/make_impact.sh` and run by `run_impact.sh`; set-up and results in [docs/VERIFICATION.md §2.5](../../../../docs/VERIFICATION.md#25-drop-impact-on-a-rigid-wall).

Drop: liquid Ti, D = 0.22 µm, v₀ = 495 m/s, We = 150.6, Re = 208.8. Volumes are full-circle (µm³), lengths µm, t* = (t − t_contact) v₀ / D with t_contact = 0.2 ns for every case.

| File | Cells Δr × Δy | Contact angle | Domain radius |
|---|---|---|---|
| `d11_t90.csv` | 11 × 11 nm (D/Δ = 20) | 90° | 0.6 µm |
| `d5.5_t90.csv`, `d5.5_t60.csv`, `d5.5_t140.csv` | 5.5 × 5.5 nm (D/Δ = 40) | 90°, 60°, 140° | 0.6 µm |
| `d2.75_t90.csv` | 2.75 × 2.75 nm (D/Δ = 80) | 90° | 0.6 µm |
| `liftC_t90.csv` | 49 × 15 nm (mesh C near the receiver) | 90° | 2 µm |
| `liftA_t90.csv` | 49 × 71 nm (mesh L1 near the receiver) | 90° | 2 µm |

`r_cl_um` is the outer edge of the outermost wall cell with α > 0.5, so it overstates the contact radius by half a cell on average. `p_wall_MPa` is sampled only at the writes (every 0.05 ns to 2 ns, then every 0.2 ns), so its maximum is a lower bound of the true peak.
