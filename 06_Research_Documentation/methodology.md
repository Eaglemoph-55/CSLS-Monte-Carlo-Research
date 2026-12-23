# Research Methodology

## 1. Study Overview

This project applies computational data analysis and Monte Carlo resampling methods to literature-derived Korsmeyer–Peppas (K–P) release-model parameters. The objective is to examine the distribution of calculated release-time indices across six material-structure classes and assess how publication-level clustering and individual publications influence the results.

The analysis is exploratory. It does not establish experimentally validated drug-release performance or demonstrate that the calculated indices are directly comparable physical release times across all source studies.

## 2. Dataset and Eligibility

The simulation dataset contains literature-derived K–P model records organised by material-structure class and publication.

The analysis included 472 eligible records with valid, positive, finite values for the K–P parameters:

- Release-rate constant, K
- Release exponent, n

The records were grouped into six structure classes:

- Hybrid
- Inorganic
- Lipid
- Polysaccharide
- Protein
- Synthetic

The eligible records originated from 62 publications. The number of records contributed by each publication was not uniform.

Records were retained or excluded according to parameter validity and the analysis scripts' eligibility checks. The original input dataset is not distributed in this repository pending confirmation of its provenance and redistribution permissions.

## 3. Mathematical Model

The analysis uses the empirical Korsmeyer–Peppas relationship:

\[
\frac{M_t}{M_\infty}=Kt^n
\]

where:

- \(M_t/M_\infty\) is the fractional amount released at time \(t\).
- \(K\) is the release-rate constant.
- \(n\) is the release exponent.
- \(t\) is time.

The time corresponding mathematically to 50% fractional release is calculated by rearranging the model:

\[
t_{50}=\left(\frac{0.5}{K}\right)^{1/n}
\]

The calculated \(t_{50}\) values are model-derived indices. Their interpretation as physical times depends on the consistency of the source time units and the validity of applying the fitted model at the 50% release point.

## 4. Version 1: Empirical Paired Bootstrap

The first simulation script performs an empirical bootstrap within each material-structure class.

For each class:

1. The observed K and n values are treated as paired records.
2. Pairs are sampled with replacement.
3. The corresponding \(t_{50}\) values are calculated.
4. The median \(t_{50}\) is recorded for each simulation.
5. The process is repeated for 5,000 iterations.

The median and 95% percentile interval are summarised for each structure class.

Resampling K and n together preserves their observed pairing rather than independently sampling the two parameters.

This approach estimates the resampling variability of the observed literature-record distribution under the empirical bootstrap design.

## 5. Version 2.1: Publication-Cluster Bootstrap

The second simulation approach accounts for the fact that multiple records can originate from the same publication.

For each structure class:

1. The publications contributing eligible records to that class are identified.
2. Publications are sampled with replacement, using the number of contributing publications as the sampling size.
3. All eligible records belonging to each selected publication are retained.
4. The median \(t_{50}\) is calculated from the resulting resampled records.
5. The procedure is repeated for 5,000 valid iterations per class.

This method preserves the grouping of records within sampled publications.

The resulting estimates remain record-weighted: publications contributing more eligible records can contribute more observations to a resample. The method does not impose equal weighting on every publication.

The V2.1 results are compared with V1 to examine how publication-level clustering affects the estimated medians and intervals.

## 6. Version 3.1: Distribution and Sensitivity Analysis

The third analysis script examines the calculated \(t_{50}\) distribution and the influence of individual publications.

The analysis includes:

### 6.1 Recalculation in Log Space

The \(t_{50}\) index is recalculated using a logarithmic formulation to improve numerical handling:

\[
\ln(t_{50})=\frac{\ln(0.5)-\ln(K)}{n}
\]

The recalculated values are used to examine records whose stored \(t_{50}\) values may have been affected by rounding or numerical representation.

### 6.2 Structure-Level Distribution Analysis

Descriptive statistics are calculated for each structure class, including measures of central tendency and distributional spread.

The distributions are visualised to identify differences in scale, skewness, and extreme values.

### 6.3 Publication Contributions

The number and proportion of eligible records contributed by individual publications are examined within each structure class.

This identifies classes in which a small number of publications account for a large share of the available records.

### 6.4 Leave-One-Publication-Out Analysis

Each publication is removed in turn from its corresponding structure-class dataset.

The class-level median \(t_{50}\) is recalculated after each removal. Changes relative to the full-data median are used to identify publications with substantial influence on the results.

This is a sensitivity analysis, not a method for deciding that influential publications are invalid.

## 7. Software and Reproducibility

The analysis scripts are written in Python.

The principal dependencies are listed in the repository's `requirements.txt` file:

- NumPy
- pandas
- SciPy
- Matplotlib

The scripts use paths relative to the project directory. The input dataset must be placed at the expected location:

`01_Original_Data/CSV2_KP_simulation_pool.csv`

Because the input dataset is not currently distributed in this repository, a researcher must obtain an authorised copy before reproducing the simulations.

The scripts generate numerical outputs in `04_Results/` and figures in `05_Visualizations/`.

## 8. Methodological Limitations

The results should be interpreted with the following limitations:

1. **Time-unit harmonisation:** The original time units used across all source publications have not been independently verified. The `_h` naming convention in the analysis outputs should not be treated as proof that every source record was originally measured in hours.

2. **Model applicability:** The K–P model is generally an empirical description of an applicable portion of a release profile. Calculating \(t_{50}\) from fitted parameters may involve extrapolation beyond the range over which the model was fitted.

3. **Parameter dependence:** K and n may be statistically related. The empirical bootstrap therefore resamples them as paired observations.

4. **Unequal publication contributions:** The number of records contributed by each publication varies substantially. Some structure classes are represented by relatively few publications.

5. **Extreme values:** Very large or small calculated \(t_{50}\) values may reflect parameter scale, source-unit differences, model extrapolation, or other inconsistencies. They should not be interpreted as confirmed physical release times without further source-level verification.

6. **Interpretation of intervals:** Bootstrap intervals describe variability under the specified resampling procedures. They are not direct estimates of experimental measurement error or proof of population-level differences between material classes.

7. **Exploratory scope:** The analyses identify patterns and sensitivities in the assembled literature dataset. They do not establish causal relationships or independently validate the underlying experimental studies.

## 9. Overall Interpretation

The project combines empirical bootstrap simulation, publication-cluster resampling, distributional analysis, and leave-one-publication-out sensitivity assessment.

Together, these methods provide a computational framework for examining how literature-derived K–P parameters are distributed across material classes and how strongly the resulting summaries depend on publication-level data structure.

The findings should be regarded as exploratory until source time units, model-fitting ranges, and the comparability of the underlying records have been independently verified.
