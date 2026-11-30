# Fluence sweep with the solver (threshold test): data

`sweep_343nm_214fs_71nm.csv`, written by `tools/benchmarks/threshold_analyze.py` (columns explained in its docstring). One row per 1-D column built by `tools/benchmarks/make_threshold.sh` and run by `run_threshold.sh` to 315 ps. Figure: `figures/validation/threshold_sweep.png` (`tools/benchmarks/plot_threshold.py`). Discussion: [docs/VALIDATION.md §6](../../../../docs/VALIDATION.md#6-level-4-sub-model-validation) and [docs/INVESTIGATION_LOG.md §18](../../../../docs/INVESTIGATION_LOG.md#18-fluence-sweep-with-the-solver-the-threshold-test-30-nov).

Conditions: those of the mesh-study case. That is a 71.4 nm Ti film irradiated through the glass at 343 nm with a 214 fs (FWHM) pulse, with the released physics and numerics, at the beam centre. `F0_mJcm2` is the peak fluence before the glass (332 mJ/cm² in the mesh-study case); on the film it is 0.87545 F0.

These are predictions of the model, not measurements. The model has no latent heat of melting and no phase explosion, and it caps the evaporation closures at 10,000 K.
