# CSLS Monte Carlo Research

## Overview

This repository contains a Python-based computational research project applying empirical Monte Carlo resampling to literature-derived Korsmeyer–Peppas (KP) drug-release kinetic parameters. The project examines variation in reported KP parameters across six material-structure classes and investigates how publication clustering and influential publications affect the resulting model-derived release-time index.

The work is exploratory. It is not intended to establish clinical, formulation-performance, or population-level conclusions.

## Research objectives

1. Validate and analyse a pooled dataset of reported KP kinetic parameters.
2. Use paired empirical resampling of the KP parameters to preserve the observed relationship between each record's parameters.
3. Compare record-level bootstrap results with a publication-cluster bootstrap.
4. Examine the distribution and sensitivity of the calculated half-release-time index across material-structure classes.
5. Assess publication influence using leave-one-publication-out analysis.

## Dataset

The analysis dataset contains 472 eligible KP records associated with 62 publications and six material-structure classes: Hybrid, Inorganic, Lipid, Polysaccharide, Protein, and Synthetic.

The working dataset was reconciled against eligible KP records in the source database using publication identity and the paired kinetic parameters (K and n). Original record identifiers were retained because the two files used different identifier systems.

The underlying source database and pooled input data are not included in this initial repository release. They should only be added if provenance, citation requirements, and redistribution permissions can be established. Consequently, the analyses are not independently reproducible from this repository alone at this stage.

## Methods

### Korsmeyer–Peppas model

The KP relationship is commonly expressed as:

\[
M_t/M_\infty = Kt^n
\]

where K is the release-rate constant, n is the release exponent, and t is time. The half-release-time index was calculated algebraically as:

\[
t_{50} = (0.5/K)^{1/n}
\]

For the sensitivity analysis, t50 was recalculated from the original K and n values in log space to avoid loss of very small positive values caused by prior rounding of calculated t50 values.

### Version 1: empirical record-level bootstrap

The initial engine performs paired empirical resampling of observed K,n records within each structure class. It estimates a median t50 index and percentile-based 95% bootstrap interval for each class. The parameter pairs remain together during resampling.

### Version 2.1: publication-cluster bootstrap

The corrected V2.1 analysis resamples publications within each structure class, selecting the same number of contributing publications as observed for that class. All eligible records belonging to a selected publication are retained in that bootstrap sample.

This approach accounts for clustering of records within publications. It remains record-weighted within each resampled set of publication clusters: publications contributing more records can therefore contribute more observations to the resulting distribution.

### Version 3.1: publication influence and sensitivity

The V3.1 analysis recalculates t50 from K and n in log space, examines the distribution of the derived index, summarises publication contributions, and performs leave-one-publication-out sensitivity analysis.

The analysis identifies sensitivity to influential publications. It does not establish that extreme calculated values are physically plausible.

## Preliminary findings

The 472-record dataset spans six material-structure classes and 62 publications. Publication representation is uneven. One publication contributes 194 of the 233 Synthetic records (83.3%). The Inorganic and Lipid classes are supported by relatively few publications (two and three, respectively).

The V3.1 recalculated median t50 indices were:

| Structure class | Records | Median t50 index (assumed hours) |
|---|---:|---:|
| Protein | 41 | 3.483389 |
| Polysaccharide | 63 | 3.561598 |
| Synthetic | 233 | 0.001389 |
| Hybrid | 114 | 0.134607 |
| Lipid | 16 | 0.00001181 |
| Inorganic | 5 | 5.885542 |

These values are mathematical outputs under a common-hour assumption, not verified experimentally comparable release times. They should be interpreted cautiously.

The publication-level sensitivity analysis found substantial changes in some class medians when individual publications were omitted. The Synthetic class was particularly sensitive to the publication contributing most of its records. The Inorganic result is also fragile because it is based on only two contributing publications.

## Visual Results

### Version 1: Empirical Bootstrap

![V1 Monte Carlo median t50 comparison](05_Visualizations/KP_MC_median_t50_comparison_v1.png)

### Version 2.1: Publication-Cluster Bootstrap

![V1 and V2.1 comparison](05_Visualizations/KP_MC_v1_v2_1_comparison.png)

### Version 3.1: Distribution and Sensitivity Analysis

![t50 distribution by material structure](05_Visualizations/KP_v3_1_t50_distribution_by_structure.png)

## Additional Research Documentation

- [Research Methodology](06_Research_Documentation/methodology.md)
- [Data Management and Reproducibility Guide](06_Research_Documentation/data_and_reproducibility.md)
- [Download the Full Research Report (PDF)](06_Research_Documentation/CSLS_Monte_Carlo_Research_Report.pdf)

## Important limitations

1. **Time-unit harmonisation is unverified.** The original source papers' time units have not been independently checked across all records. The t50 values are therefore reported as indices under an assumed common-hour convention.
2. **KP model validity is conditional.** The KP model is generally applied over an initial portion of a release profile and should not be extrapolated indefinitely. Source release curves and fitting ranges are not available for independent verification in this repository.
3. **Extreme values require source-level review.** Very small or very large calculated t50 values may reflect parameter conventions, time-unit differences, data transcription, or extrapolation. They are not automatically evidence of physically realistic release behaviour.
4. **Publication coverage is unbalanced.** Some classes contain few publications, and some have highly influential publications. Cluster-bootstrap intervals and leave-one-publication-out results should be interpreted in light of these limitations.
5. **The bootstrap does not represent every source of uncertainty.** These analyses describe variation in the available reported parameter records. They do not automatically quantify experimental measurement error, between-laboratory effects, or population-level uncertainty.
6. **Source data redistribution is pending.** The original database and pooled input file are not included until their provenance and redistribution conditions are clarified.

Accordingly, the outputs are exploratory summaries of a literature-derived parameter collection. They should not be used alone to rank formulations or predict real-world product performance.

## Repository contents

- `03_Simulation_Engine/` — Python simulation and sensitivity-analysis scripts.
- `04_Results/` — numerical outputs from the empirical bootstrap, publication-cluster bootstrap, and sensitivity analyses.
- `05_Visualizations/` — figures illustrating the simulation results and sensitivity analyses.
- `06_Research_Documentation/` — supporting methodological notes and data documentation.
- `requirements.txt` — Python package versions used in the project.
- `.gitignore` — files and directories excluded from version control.

The input dataset is not included in this repository pending confirmation of its provenance and redistribution permissions.
## Software environment

The project was run in Python 3.14.6 with NumPy 2.4.6, pandas 3.0.3, SciPy 1.18.0, and Matplotlib 3.11.0.

See `requirements.txt` for the package list. Reproducing the published analyses requires the authorised input dataset, the corresponding simulation scripts, and compatible package versions. Differences in these components may affect the results.

## Research integrity and status

This is an independent computational research project. The repository documents the scripts, numerical outputs, visualisations, and methodology supporting the exploratory analyses. It is not, by itself, a peer-reviewed publication. Release v0.1.0 represents the published computational work documented in this repository. Any future substantive corrections or improvements will be documented in subsequent releases.

## Citation

The project has an initial published release, v0.1.0. Citation metadata are provided in the repository's `CITATION.cff` file. The release contains the simulation scripts, selected numerical outputs, visualisations, and supporting research documentation.

## Published Release

**Current release:** v0.1.0

[View CSLS Monte Carlo Research v0.1.0](https://github.com/Eaglemoph-55/CSLS-Monte-Carlo-Research/releases/tag/v0.1.0)
