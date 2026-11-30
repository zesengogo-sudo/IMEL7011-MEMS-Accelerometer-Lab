# IMEL7011 MEMS Accelerometer Lab

Second-order mechanical modeling, simulation, and validation of a capacitive MEMS accelerometer (Boga et al., IEEE MEMS 2009, Table 2), plus a reusable `mems-analyzer` skill.

## Directory Structure
- `matlab/build_and_run_mems_lab.m` — Automated MATLAB/Simulink R2024b builder & runner (`mems_accelerometer_lab.slx`)
- `python/verify_models.py` — Fixed-step RK4 (`dt = 1e-6 s`) numerical verification & figure generator
- `figures/` — Generated step, damping comparison, and Bode validation plots
- `skill/mems-analyzer/` — Reusable MEMS parameter conversion & response analysis skill (`SKILL.md`, CLI, and 3-case test suite)
- `report/IMEL7011_Experiment_Report.md` — Final lab report
