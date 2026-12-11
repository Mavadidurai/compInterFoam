# Algorithms of the solver's models

One document per physical model of `compInterFoam` (the fs-LIFT solver in `../../src/`). For each model:

1. **What it computes**: the equations, with references to [docs/MODEL.md](../MODEL.md) for their derivation.
2. **Algorithm**: the numbered steps the code performs, in the order it performs them, with the inputs it reads from the case dictionaries.
3. **Implementation**: where each step lives (`file`, function, line range), and the safeguards, limiters and switches it applies.
4. **Tests**: which verification test checks it ([docs/VERIFICATION.md](../VERIFICATION.md)).

The line numbers refer to the commit named at the top of each document; they move as the code changes.

## Contents

| # | Model | Document | Main source files |
|---|---|---|---|
| 0 | Time step and order of operations | [00_solver_loop.md](00_solver_loop.md) | `compInterFoam.C`, `createFields.H` |
| 0a | Main program and field set-up, line by line (start-up checks, every input, diagnostics tracker and CSV, energy audit) | [00a_main_program_and_fields.md](00a_main_program_and_fields.md) | `compInterFoam.C`, `createFields.H`, `postProcess.H` |
| 1 | Laser energy deposition | [01_laser.md](01_laser.md) | `femtosecondLaserModel.C/H` |
| 2 | Two-temperature model (electrons and lattice) | [02_two_temperature.md](02_two_temperature.md) | `twoTemperatureModel.C/H`, `TEqn.H` |
| 2a | Gas temperature and gas–metal heat flux, line by line | [02a_TEqn.md](02a_TEqn.md) | `TEqn.H` |
| 3 | Interface transport (volume of fluid, MULES, compression) | [03_interface_transport.md](03_interface_transport.md) | `alphaEqn.H`, `alphaSuSp.H`, `compressibleAlphaEqnSubCycle.H` |
| 4 | Mixture properties and phase change (Hertz–Knudsen evaporation, saturation pressure) | [04_phase_change.md](04_phase_change.md) | `twoPhaseMixtureThermo.C/H`, `nearCriticalClosure.H` |
| 5 | Recoil pressure | [05_recoil.md](05_recoil.md) | `advancedInterfaceCapturing.C` |
| 6 | Trapped-vapour pocket (ideal-saturated and van der Waals) | [06_vapour_pocket.md](06_vapour_pocket.md) | `advancedInterfaceCapturing.C` |
| 7 | Momentum, pressure and surface tension | [07_momentum_pressure.md](07_momentum_pressure.md) | `UEqn.H`, `pEqn.H` |
| 8 | Explosive boiling (layer marking, conversion, latent heat) | [08_explosive_boiling.md](08_explosive_boiling.md) | `explosiveBoiling.C/H` |
| 9 | Gas–metal heat exchange (Kapitza) | [09_gas_metal_exchange.md](09_gas_metal_exchange.md) | `twoTemperatureModel.C` |
| 10 | Older optional sub-models (phase explosion, plasma, droplet breakup; off in the cases) | [10_enhanced_lift_physics.md](10_enhanced_lift_physics.md) | `enhancedLIFTPhysics.C/H` |
| 11 | Transport model (laminar viscosity) | [11_transport_model.md](11_transport_model.md) | `compressibleInterPhaseTransportModel.C/H` |

Status: all twelve documents written (11 Dec 2026), from the source at commit `4fbae97`.

**How they were made, and their limits:**
- Each document was written by reading the source; the step order, formulas, defaults and line numbers were taken from the code, not from memory.
- The line numbers are for orientation and drift as the code changes.
- Where a document quotes a test result it comes from [VERIFICATION.md](../VERIFICATION.md), [VALIDATION.md](../VALIDATION.md) or the near-critical plan's checks.
- Several sub-models carry constants with no source; each document says which.
