# Simulation Engine

This directory contains the three Python scripts used in the CSLS Monte Carlo research project.

## Analysis scripts

| Script | Purpose |
|---|---|
| `kp_monte_carlo_engine_v1.py` | Paired empirical bootstrap of K,n records within each material-structure class. |
| `kp_monte_carlo_engine_v2.py` | Publication-cluster bootstrap, retaining records from sampled publications together. This is the corrected V2.1 implementation. |
| `kp_sensitivity_analysis_v3_1.py` | Recalculates t50 in log space and examines publication contributions and leave-one-publication-out sensitivity. |

## Input data

The scripts expect the input file:

`01_Original_Data/CSV2_KP_simulation_pool.csv`

The input dataset is not currently distributed in this repository. The scripts therefore require the authorised input file to be placed in the expected directory before execution.

## Output directories

The scripts create or use:

- `04_Results/` — numerical summaries and simulation outputs.
- `05_Visualizations/` — generated figures.

## Running the scripts

Install the packages listed in the repository's root `requirements.txt`, then execute the scripts from this directory or through a Python IDE.

The scripts use paths relative to their project location rather than a machine-specific Windows directory.

## Important interpretation note

The calculated t50 values are model-derived indices. Source time-unit harmonisation and the validity of extrapolating the Korsmeyer–Peppas model beyond its fitted release range have not been independently established for every record. Interpret results as exploratory.
