# -*- coding: utf-8 -*-
"""
Created on Tue Dec 22 11:25:38 2026

@author: user
"""


"""
CSLS MONTE CARLO SIMULATION ENGINE - VERSION 1
Korsmeyer-Peppas release kinetics

Method:
Non-parametric paired bootstrap of literature-derived K and n records.

Primary outcomes:
- Median t50 by molecular structure
- 95% bootstrap confidence intervals
- Burst, Controlled and Sustained release proportions

Author: Research project
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# ============================================================
# 1. PROJECT CONFIGURATION
# ============================================================

ROOT = Path(
    r"C:\Users\user\Documents\ERASMUS\COMPUTATION"
    r"\Monte Carlo Research\Project01_Drug Release"
)

DATA_FILE = ROOT / "01_Original_Data" / "CSV2_KP_simulation_pool.csv"
RESULTS_DIR = ROOT / "04_Results"
FIGURES_DIR = ROOT / "05_Visualizations"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)
FIGURES_DIR.mkdir(parents=True, exist_ok=True)

N_ITERATIONS = 5000
RANDOM_SEED = 42
CONFIDENCE_LEVEL = 0.95

MOLECULAR_ORDER = [
    "Protein",
    "Polysaccharide",
    "Synthetic",
    "Hybrid",
    "Lipid",
    "Inorganic"
]


# ============================================================
# 2. KINETIC CLASSIFICATION
# ============================================================

def classify_release(t50):
    if t50 < 1:
        return "Burst"
    elif t50 < 24:
        return "Controlled"
    else:
        return "Sustained"


# ============================================================
# 3. LOAD AND VALIDATE DATA
# ============================================================

def load_and_validate_data():

    print("\n" + "=" * 65)
    print("CSLS MONTE CARLO SIMULATION ENGINE - VERSION 1")
    print("=" * 65)

    if not DATA_FILE.exists():
        raise FileNotFoundError(
            f"Dataset not found:\n{DATA_FILE}"
        )

    df = pd.read_csv(DATA_FILE, encoding="utf-8-sig")
    df.columns = df.columns.str.strip()

    required = [
        "K", "n", "Publication",
        "Molecular_Structure", "t50_h"
    ]

    missing_columns = [
        col for col in required if col not in df.columns
    ]

    if missing_columns:
        raise ValueError(
            f"Required columns missing: {missing_columns}"
        )

    for col in ["K", "n", "t50_h"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    df = df.dropna(
        subset=["K", "n", "t50_h", "Molecular_Structure"]
    ).copy()

    df = df[
        (df["K"] > 0) &
        (df["n"] > 0)
    ].copy()

    # Recalculate t50 independently.
    df["t50_recalculated_h"] = (
        0.5 / df["K"]
    ) ** (1 / df["n"])

    # Confirm that the supplied t50 values agree.
    difference = np.abs(
        df["t50_h"] - df["t50_recalculated_h"]
    )

    mismatch_count = int((difference > 0.001).sum())

    print("\nDATA VALIDATION")
    print("-" * 40)
    print("Records loaded:", len(df))
    print("t50 mismatches beyond 0.001 h:", mismatch_count)
    print("Maximum absolute t50 difference:",
          round(difference.max(), 8))

    if mismatch_count > 0:
        raise ValueError(
            "t50 validation failed. Stop and inspect the dataset "
            "before running the simulation."
        )

    # Use independently recalculated values.
    df["t50_h"] = df["t50_recalculated_h"]

    df["Release_Group"] = df["t50_h"].apply(
        classify_release
    )

    print("\nRecords by molecular structure:")
    print(df["Molecular_Structure"].value_counts())

    print("\nRecords with n > 1:",
          int((df["n"] > 1).sum()))

    return df


# ============================================================
# 4. MONTE CARLO BOOTSTRAP
# ============================================================

def run_monte_carlo(df):

    rng = np.random.default_rng(RANDOM_SEED)

    results = []
    all_iterations = []

    alpha = 1 - CONFIDENCE_LEVEL

    print("\n" + "=" * 65)
    print("STARTING MONTE CARLO SIMULATION")
    print("=" * 65)

    for structure in MOLECULAR_ORDER:

        group = df[
            df["Molecular_Structure"] == structure
        ].copy()

        if len(group) == 0:
            continue

        t50 = group["t50_h"].to_numpy()
        n_records = len(t50)

        # Preserve each observed K-n pair by resampling
        # complete records rather than sampling K and n separately.
        sampled_indices = rng.integers(
            low=0,
            high=n_records,
            size=(N_ITERATIONS, n_records)
        )

        sampled_t50 = t50[sampled_indices]

        # Median t50 for every bootstrap iteration.
        simulated_medians = np.median(
            sampled_t50, axis=1
        )

        # Release classification for each sampled record.
        burst = sampled_t50 < 1
        controlled = (
            (sampled_t50 >= 1) &
            (sampled_t50 < 24)
        )
        sustained = sampled_t50 >= 24

        # Percentage in each release category.
        burst_pct = burst.mean(axis=1) * 100
        controlled_pct = controlled.mean(axis=1) * 100
        sustained_pct = sustained.mean(axis=1) * 100

        # Bootstrap percentile confidence intervals.
        median_ci = np.quantile(
            simulated_medians,
            [alpha / 2, 1 - alpha / 2]
        )

        burst_ci = np.quantile(
            burst_pct,
            [alpha / 2, 1 - alpha / 2]
        )

        controlled_ci = np.quantile(
            controlled_pct,
            [alpha / 2, 1 - alpha / 2]
        )

        sustained_ci = np.quantile(
            sustained_pct,
            [alpha / 2, 1 - alpha / 2]
        )

        # Observed values in the original group.
        observed_groups = np.array([
            classify_release(value) for value in t50
        ])

        observed_burst = (
            np.mean(observed_groups == "Burst") * 100
        )

        observed_controlled = (
            np.mean(observed_groups == "Controlled") * 100
        )

        observed_sustained = (
            np.mean(observed_groups == "Sustained") * 100
        )

        n_above_one = int((group["n"] > 1).sum())

        results.append({
            "Molecular_Structure": structure,
            "n_records": n_records,

            "Observed_Median_t50_h": np.median(t50),
            "MC_Median_t50_h": np.median(simulated_medians),
            "t50_CI95_Lower_h": median_ci[0],
            "t50_CI95_Upper_h": median_ci[1],

            "Observed_Burst_pct": observed_burst,
            "MC_Burst_pct": np.median(burst_pct),
            "Burst_CI95_Lower": burst_ci[0],
            "Burst_CI95_Upper": burst_ci[1],

            "Observed_Controlled_pct": observed_controlled,
            "MC_Controlled_pct": np.median(controlled_pct),
            "Controlled_CI95_Lower": controlled_ci[0],
            "Controlled_CI95_Upper": controlled_ci[1],

            "Observed_Sustained_pct": observed_sustained,
            "MC_Sustained_pct": np.median(sustained_pct),
            "Sustained_CI95_Lower": sustained_ci[0],
            "Sustained_CI95_Upper": sustained_ci[1],

            "Records_n_above_1": n_above_one,
            "Small_Sample_Warning": (
                "Interpret cautiously" if n_records < 20 else ""
            )
        })

        # Retain every iteration for reproducibility and further analysis.
        iteration_df = pd.DataFrame({
            "Molecular_Structure": structure,
            "Iteration": np.arange(1, N_ITERATIONS + 1),
            "Median_t50_h": simulated_medians,
            "Burst_pct": burst_pct,
            "Controlled_pct": controlled_pct,
            "Sustained_pct": sustained_pct
        })

        all_iterations.append(iteration_df)

        print(
            f"{structure:16s} | "
            f"n = {n_records:3d} | "
            f"Median t50 = {np.median(t50):.4f} h"
        )

    summary = pd.DataFrame(results)

    iterations = pd.concat(
        all_iterations,
        ignore_index=True
    )

    return summary, iterations


# ============================================================
# 5. SAVE RESULTS
# ============================================================

def save_results(summary, iterations):

    summary_file = (
        RESULTS_DIR / "KP_MC_group_summary_v1.csv"
    )

    iterations_file = (
        RESULTS_DIR / "KP_MC_bootstrap_iterations_v1.csv"
    )

    summary.to_csv(summary_file, index=False)
    iterations.to_csv(iterations_file, index=False)

    print("\nRESULTS SAVED")
    print("-" * 40)
    print(summary_file)
    print(iterations_file)


# ============================================================
# 6. GENERATE COMPARISON GRAPH
# ============================================================

def generate_graph(summary):

    structures = summary["Molecular_Structure"]
    medians = summary["MC_Median_t50_h"]

    lower = summary["t50_CI95_Lower_h"]
    upper = summary["t50_CI95_Upper_h"]

    lower_error = medians - lower
    upper_error = upper - medians

    fig, ax = plt.subplots(figsize=(10, 6))

    ax.errorbar(
        structures,
        medians,
        yerr=[lower_error, upper_error],
        fmt="o",
        capsize=5
    )

    ax.set_yscale("log")

    ax.set_title(
        "Monte Carlo Bootstrap: Median t50 by Molecular Structure"
    )

    ax.set_xlabel("Molecular Structure")
    ax.set_ylabel("Median t50 (hours), log scale")

    ax.grid(True, which="both", linestyle="--", alpha=0.4)

    plt.xticks(rotation=25)
    plt.tight_layout()

    graph_file = (
        FIGURES_DIR / "KP_MC_median_t50_comparison_v1.png"
    )

    plt.savefig(graph_file, dpi=300)
    plt.close()

    print("\nGRAPH SAVED:")
    print(graph_file)


# ============================================================
# 7. MAIN EXECUTION
# ============================================================

def main():

    df = load_and_validate_data()

    summary, iterations = run_monte_carlo(df)

    save_results(summary, iterations)

    generate_graph(summary)

    print("\n" + "=" * 65)
    print("MONTE CARLO SIMULATION COMPLETED SUCCESSFULLY")
    print("=" * 65)

    print("\nFINAL GROUP SUMMARY")
    print(
        summary[
            [
                "Molecular_Structure",
                "n_records",
                "MC_Median_t50_h",
                "t50_CI95_Lower_h",
                "t50_CI95_Upper_h"
            ]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    main()
