# -*- coding: utf-8 -*-
"""
Created on Tue Dec 22 14:19:52 2026

@author: user
"""

# -*- coding: utf-8 -*-
"""
Created on Tue Dec 22 13:46:43 2026

@author: user
"""


# ============================================================
# CSLS MONTE CARLO SIMULATION PROJECT
# VERSION 3: PUBLICATION INFLUENCE AND SENSITIVITY ANALYSIS
#
# Purpose:
# 1. Examine extreme t50 values.
# 2. Quantify publication contributions.
# 3. Conduct leave-one-publication-out sensitivity analysis.
# 4. Visualise t50 distributions by molecular structure.
#
# Original data are not modified.
# ============================================================

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# ============================================================
# 1. PROJECT PATHS
# ============================================================

PROJECT_DIR = Path(
    r"C:\Users\user\Documents\ERASMUS\COMPUTATION"
    r"\Monte Carlo Research\Project01_Drug Release"
)

DATA_FILE = (
    PROJECT_DIR /
    "01_Original_Data" /
    "CSV2_KP_simulation_pool.csv"
)

RESULTS_DIR = PROJECT_DIR / "04_Results"
GRAPH_DIR = PROJECT_DIR / "05_Visualizations"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)
GRAPH_DIR.mkdir(parents=True, exist_ok=True)


# ============================================================
# 2. LOAD AND VALIDATE DATA
# ============================================================

print("\n" + "=" * 70)
print("CSLS MONTE CARLO SIMULATION ENGINE - VERSION 3")
print("PUBLICATION INFLUENCE AND SENSITIVITY ANALYSIS")
print("=" * 70)

df = pd.read_csv(DATA_FILE)

print("\nT50 PRECISION AND UNDERFLOW INVESTIGATION")
print("-" * 60)

check = df.copy()

check["K"] = pd.to_numeric(check["K"], errors="coerce")
check["n"] = pd.to_numeric(check["n"], errors="coerce")

# Calculate log10(t50) without directly exponentiating
check["log10_t50_recalculated"] = (
    np.log10(0.5 / check["K"]) / check["n"]
)

# Recalculate t50 using standard floating-point precision
check["t50_recalculated"] = np.power(
    10.0,
    check["log10_t50_recalculated"]
)

print(
    "Records with recalculated t50 equal to zero:",
    (check["t50_recalculated"] == 0).sum()
)

print(
    "Records with positive recalculated t50:",
    (check["t50_recalculated"] > 0).sum()
)

print("\nRecalculated log10(t50) summary:")
print(check["log10_t50_recalculated"].describe())

print("\nOriginal versus recalculated values:")
affected = check[check["t50_h"] <= 0]

print(
    affected[
        [
            "Publication",
            "Molecular_Structure",
            "K",
            "n",
            "t50_h",
            "log10_t50_recalculated",
            "t50_recalculated"
        ]
    ].head(20).to_string(index=False)
)

print("\nRecalculated t50 by structure:")
print(
    check.groupby("Molecular_Structure")[
        "t50_recalculated"
    ].agg(["count", "min", "median", "max"])
)

print("\nNON-POSITIVE t50 INVESTIGATION")
print("-" * 60)

check = df.copy()

check["t50_h"] = pd.to_numeric(
    check["t50_h"], errors="coerce"
)

invalid = check[check["t50_h"] <= 0].copy()

print("Records investigated:", len(invalid))

print("\nAvailable columns:")
print(check.columns.tolist())

for col in ["K", "n"]:
    if col in invalid.columns:
        invalid[col] = pd.to_numeric(
            invalid[col], errors="coerce"
        )

        print(f"\n{col} summary:")
        print(invalid[col].describe())

        print(
            f"Non-positive {col}:",
            (invalid[col] <= 0).sum()
        )

print("\nFirst 15 affected records:")
display_columns = [
    col for col in [
        "Publication",
        "Molecular_Structure",
        "K",
        "n",
        "t50_h"
    ]
    if col in invalid.columns
]

print(invalid[display_columns].head(15).to_string(index=False))

print("\nINPUT FILE DIAGNOSTIC")
print("-" * 50)

print("Total input records:", len(df))
print("Missing Publication:", df["Publication"].isna().sum())
print("Missing Molecular_Structure:", df["Molecular_Structure"].isna().sum())
print("Missing t50_h:", df["t50_h"].isna().sum())

t50_numeric = pd.to_numeric(
    df["t50_h"],
    errors="coerce"
)

print(
    "Non-numeric or missing t50_h:",
    t50_numeric.isna().sum()
)

print(
    "Infinite t50_h:",
    np.isinf(t50_numeric).sum()
)

print(
    "Zero or negative t50_h:",
    (t50_numeric <= 0).sum()
)

print(
    "Valid positive finite t50_h:",
    (
        t50_numeric.notna() &
        np.isfinite(t50_numeric) &
        (t50_numeric > 0)
    ).sum()
)


# Validate the original kinetic parameters
required_columns = [
    "Publication",
    "Molecular_Structure",
    "K",
    "n"
]

missing_columns = [
    column for column in required_columns
    if column not in df.columns
]

if missing_columns:
    raise ValueError(
        f"Missing required columns: {missing_columns}"
    )

# Convert kinetic parameters to numeric
df["K"] = pd.to_numeric(df["K"], errors="coerce")
df["n"] = pd.to_numeric(df["n"], errors="coerce")

# Remove records with missing or invalid identifiers/parameters
df = df.dropna(subset=required_columns).copy()

df = df[
    np.isfinite(df["K"]) &
    np.isfinite(df["n"]) &
    (df["K"] > 0) &
    (df["n"] > 0)
].copy()

if df.empty:
    raise ValueError("No valid kinetic records remain.")

# Recalculate t50 from the original K and n values.
# Logarithmic calculation avoids premature numerical underflow.
df["log10_t50_h"] = (
    np.log10(0.5 / df["K"]) / df["n"]
)

df["t50_h"] = np.power(
    10.0,
    df["log10_t50_h"]
)

# Final numerical validation
df = df[
    np.isfinite(df["t50_h"]) &
    (df["t50_h"] > 0)
].copy()

if df.empty:
    raise ValueError("No valid positive t50 records remain.")

print("\nDATASET CHECK")
print("-" * 50)
print("Eligible records:", len(df))
print("Unique publications:", df["Publication"].nunique())
print("Molecular structures:", df["Molecular_Structure"].nunique())
print("Minimum recalculated t50 (h):", df["t50_h"].min())
print("Maximum recalculated t50 (h):", df["t50_h"].max())



df = df[
    np.isfinite(df["t50_h"]) &
    (df["t50_h"] > 0)
].copy()

if df.empty:
    raise ValueError(
        "No valid positive t50 records remain."
    )

print("\nDATASET CHECK")
print("-" * 50)

print(f"Eligible records: {len(df)}")

print(
    "Unique publications:",
    df["Publication"].nunique()
)

print(
    "Molecular structures:",
    df["Molecular_Structure"].nunique()
)


# ============================================================
# 3. EXTREME-VALUE AND DISTRIBUTION ANALYSIS
# ============================================================

print("\n" + "=" * 70)
print("1. EXTREME-VALUE AND DISTRIBUTION ANALYSIS")
print("=" * 70)

structure_summaries = []
extreme_records = []

for structure, group in df.groupby(
    "Molecular_Structure"
):

    values = group["t50_h"].to_numpy()

    q1 = np.quantile(values, 0.25)
    median = np.median(values)
    q3 = np.quantile(values, 0.75)

    iqr = q3 - q1

    lower_fence = q1 - 1.5 * iqr
    upper_fence = q3 + 1.5 * iqr

    lower_outliers = np.sum(values < lower_fence)
    upper_outliers = np.sum(values > upper_fence)

    structure_summaries.append({

        "Molecular_Structure": structure,
        "Record_Count": len(group),
        "Publication_Count": group["Publication"].nunique(),

        "Minimum_t50_h": np.min(values),
        "Q1_t50_h": q1,
        "Median_t50_h": median,
        "Mean_t50_h": np.mean(values),
        "Q3_t50_h": q3,
        "Maximum_t50_h": np.max(values),

        "IQR_t50_h": iqr,
        "Standard_Deviation_h": np.std(values, ddof=1)
        if len(values) > 1 else np.nan,

        "Skewness": pd.Series(values).skew(),

        "Lower_Outlier_Count": lower_outliers,
        "Upper_Outlier_Count": upper_outliers
    })

    # Identify the ten smallest records.
    lowest = group.nsmallest(
        min(10, len(group)),
        "t50_h"
    ).copy()

    lowest["Extreme_Type"] = "Lowest"

    # Identify the ten largest records.
    highest = group.nlargest(
        min(10, len(group)),
        "t50_h"
    ).copy()

    highest["Extreme_Type"] = "Highest"

    extreme_records.extend([
        lowest,
        highest
    ])

structure_summary = pd.DataFrame(
    structure_summaries
)

extreme_records = pd.concat(
    extreme_records,
    ignore_index=True
)

structure_summary.to_csv(
    RESULTS_DIR /
    "KP_V3_structure_distribution_summary.csv",
    index=False
)

extreme_records.to_csv(
    RESULTS_DIR /
    "KP_V3_extreme_t50_records.csv",
    index=False
)

print(
    structure_summary.to_string(index=False)
)


# ============================================================
# 4. PUBLICATION CONTRIBUTION ANALYSIS
# ============================================================

print("\n" + "=" * 70)
print("2. PUBLICATION CONTRIBUTION ANALYSIS")
print("=" * 70)

publication_contributions = []

for structure, group in df.groupby(
    "Molecular_Structure"
):

    total_records = len(group)

    publication_counts = (
        group.groupby("Publication")
        .size()
        .sort_values(ascending=False)
    )

    for publication, record_count in publication_counts.items():

        publication_contributions.append({

            "Molecular_Structure": structure,
            "Publication": publication,

            "Record_Count": int(record_count),

            "Structure_Record_Count": total_records,

            "Record_Contribution_pct": (
                record_count / total_records
            ) * 100,

            "Publication_Rank": (
                publication_counts.index.get_loc(publication) + 1
            )
        })

publication_report = pd.DataFrame(
    publication_contributions
)

publication_report.to_csv(
    RESULTS_DIR /
    "KP_V3_publication_contributions.csv",
    index=False
)

print(
    publication_report.sort_values(
        [
            "Molecular_Structure",
            "Record_Count"
        ],
        ascending=[True, False]
    ).to_string(index=False)
)


# ============================================================
# 5. LEAVE-ONE-PUBLICATION-OUT ANALYSIS
# ============================================================

print("\n" + "=" * 70)
print("3. LEAVE-ONE-PUBLICATION-OUT SENSITIVITY ANALYSIS")
print("=" * 70)

influence_results = []

for structure, group in df.groupby(
    "Molecular_Structure"
):

    original_median = group["t50_h"].median()

    publication_list = (
        group["Publication"].unique()
    )

    for publication in publication_list:

        reduced_group = group[
            group["Publication"] != publication
        ]

        if reduced_group.empty:
            continue

        reduced_median = (
            reduced_group["t50_h"].median()
        )

        absolute_change = (
            reduced_median - original_median
        )

        percentage_change = (
            absolute_change / original_median
        ) * 100

        removed_records = (
            group["Publication"] == publication
        ).sum()

        influence_results.append({

            "Molecular_Structure": structure,
            "Publication_Removed": publication,

            "Original_Record_Count": len(group),
            "Records_Removed": int(removed_records),

            "Publication_Contribution_pct": (
                removed_records / len(group)
            ) * 100,

            "Original_Median_t50_h": original_median,

            "Median_After_Removal_h": reduced_median,

            "Absolute_Median_Change_h": absolute_change,

            "Absolute_Percentage_Change": abs(
                percentage_change
            ),

            "Signed_Percentage_Change": percentage_change
        })

influence_report = pd.DataFrame(
    influence_results
)

influence_report = influence_report.sort_values(
    [
        "Molecular_Structure",
        "Absolute_Percentage_Change"
    ],
    ascending=[True, False]
)

influence_report.to_csv(
    RESULTS_DIR /
    "KP_V3_leave_one_publication_out.csv",
    index=False
)

print(
    influence_report.to_string(index=False)
)


# ============================================================
# 6. IDENTIFY MOST INFLUENTIAL PUBLICATION PER STRUCTURE
# ============================================================

most_influential = (
    influence_report
    .groupby("Molecular_Structure", group_keys=False)
    .head(1)
    .copy()
)

most_influential.to_csv(
    RESULTS_DIR /
    "KP_V3_most_influential_publications.csv",
    index=False
)

print("\nMOST INFLUENTIAL PUBLICATION BY STRUCTURE")
print("-" * 65)

print(
    most_influential[
        [
            "Molecular_Structure",
            "Publication_Removed",
            "Records_Removed",
            "Original_Median_t50_h",
            "Median_After_Removal_h",
            "Absolute_Percentage_Change"
        ]
    ].to_string(index=False)
)


# ============================================================
# 7. DISTRIBUTION VISUALISATION
# ============================================================

print("\n" + "=" * 70)
print("4. GENERATING DISTRIBUTION VISUALISATION")
print("=" * 70)

structures = sorted(
    df["Molecular_Structure"].unique()
)

fig, axes = plt.subplots(
    2,
    3,
    figsize=(15, 10)
)

axes = axes.flatten()

rng = np.random.default_rng(42)

for ax, structure in zip(axes, structures):

    group = df[
        df["Molecular_Structure"] == structure
    ]

    values = group["t50_h"].to_numpy()

    ax.boxplot(
        values,
        vert=True,
        showfliers=True
    )

    # Add individual observations with slight horizontal jitter.
    jitter = rng.uniform(
        -0.08,
        0.08,
        size=len(values)
    )

    ax.scatter(
        1 + jitter,
        values,
        alpha=0.35,
        s=18
    )

    ax.set_yscale("log")

    ax.set_title(
        f"{structure} (n={len(values)})"
    )

    ax.set_ylabel("t50 (hours, logarithmic scale)")

    ax.set_xticks([])

    ax.grid(
        True,
        axis="y",
        alpha=0.3
    )

fig.suptitle(
    "CSLS Version 3: t50 Distribution by Molecular Structure",
    fontsize=14
)

plt.tight_layout()

graph_file = (
    GRAPH_DIR /
    "KP_V3_t50_distribution_by_structure.png"
)

plt.savefig(
    graph_file,
    dpi=300,
    bbox_inches="tight"
)

plt.close()

print("\nDistribution graph saved:")
print(graph_file)


# ============================================================
# 8. FINAL OUTPUT SUMMARY
# ============================================================

print("\n" + "=" * 70)
print("VERSION 3 ANALYSIS COMPLETED")
print("=" * 70)

print("\nOUTPUT FILES")

output_files = [

    "KP_v3_1_structure_distribution_summary.csv",

    "KP_v3_1_extreme_t50_records.csv",

    "KP_v3_1_publication_contributions.csv",

    "KP_v3_1_leave_one_publication_out.csv",

    "KP_v3_1_most_influential_publications.csv"
]

for filename in output_files:
    print(RESULTS_DIR / filename)

print(graph_file)

print("\nOriginal data and previous simulation results were not modified.")
