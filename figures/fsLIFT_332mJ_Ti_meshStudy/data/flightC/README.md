# Run C (refined flight path): data

`full_run_curves_C.csv`: `tools/full_run_curves.py` on every write of run C (`flightC/`), same columns and definitions as `../flightL1/full_run_curves.csv` (run A).
First written on 27 Nov at 21:14 UTC, from 2.9625 ns (the mapped L1 state) to 7.4774 ns, and extended in the updates below; it now runs to 34.82 ns.

Comparison with run A at the same times: [docs/INVESTIGATION_LOG.md §13](../../../../docs/INVESTIGATION_LOG.md#13-run-c-refined-flight-path-22-nov).

Update 28 Nov (C at 24.47 ns): `full_run_curves_C.csv` now runs to 24.47 ns. `front_tip_C.csv` is `tools/front_tip_stats.py` at 12 times from 12 to 24.47 ns (columns in the tool's docstring). On mesh C the first counted cell above the receiver has its centre at 8.0525 µm, so `gap_um` = 0.0525 means contact (0.106 on L1). The tip reaches the receiver at 20.6 ns (23.6–23.7 ns on L1).

Final, 28 Nov (C finished; last write 34.82 ns, because the solver stopped at 34.99985 ns without writing the end time): `full_run_curves_C.csv` runs to 34.82 ns and `front_tip_C.csv` has 11 more times from 25.47 to 34.82 ns. After contact the "tip" columns of `front_tip_C.csv` describe the metal on and above the receiver, not a flying tip. `crater_C.csv` is `tools/crater_stats.py` on every write from 20.0 ns (columns in the tool's docstring). The crater depth can only take the values of the receiver cell centres (0.114, 0.209, 0.323, 0.461, 0.627, 0.828, 1.069, 1.361, 1.712, 2.136, 2.647, 3.264 µm below the top; the receiver cells grow downwards), so it is known to about half a cell. `rim_um` before about 21 ns is the jet itself, not a rim. The receiver mesh is the same as L1's, and run A's crater depths (0.323, 0.627, 1.069 µm) are the same cell centres.
