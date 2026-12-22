# -*- coding: utf-8 -*-
"""
Created on Tue Dec 22 11:39:51 2026

@author: user
"""


"""
CSLS MONTE CARLO SIMULATION ENGINE - VERSION 2.1

Publication-level cluster bootstrap for
Korsmeyer-Peppas release kinetics.

The publication is the resampling unit.
All eligible records from a selected publication
are retained together.

Outputs:
- Publication coverage by molecular structure
- Cluster-bootstrap summary statistics
- Version 1 vs Version 2 comparison
- All bootstrap iteration results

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

DATA_FILE = (
    ROOT / "01_Original_Data" /
    "CSV2_KP_simulation_pool.csv"
)

RESULTS_DIR = ROOT / "04_Results"
FIGURES_DIR = ROOT / "05_Visualizations"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)
FIGURES_DIR.mkdir(parents=True, exist_ok=True)

N_ITERATIONS = 5000
RANDOM_SEED = 2026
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
# 2. RELEASE CLASSIFICATION
# ============================================================

def classify_release(t50):

    if t50 < 1:
        return "Burst"

    elif t50 < 24:
        return "Controlled"

    return "Sustained"


# ============================================================
# 3. LOAD AND VALIDATE DATA
# ============================================================

def load_data():

    print("\n" + "=" * 70)
    print("CSLS MONTE CARLO SIMULATION ENGINE - VERSION 2")
    print("PUBLICATION-LEVEL CLUSTER BOOTSTRAP")
    print("=" * 70)

    if not DATA_FILE.exists():
        raise FileNotFoundError(DATA_FILE)

    df = pd.read_csv(
        DATA_FILE,
        encoding="utf-8-sig"
    )

    df.columns = df.columns.str.strip()

    required = [
        "Publication",
        "K",
        "n",
        "Molecular_Structure"
    ]

    missing = [
        col for col in required
        if col not in df.columns
    ]

    if missing:
        raise ValueError(
            f"Missing required columns: {missing}"
        )

    df["K"] = pd.to_numeric(
        df["K"], errors="coerce"
    )

    df["n"] = pd.to_numeric(
        df["n"], errors="coerce"
    )

    df = df.dropna(
        subset=[
            "Publication",
            "K",
            "n",
            "Molecular_Structure"
        ]
    ).copy()

    df["Publication"] = (
        df["Publication"].astype(str).str.strip()
    )

    df = df[
        (df["Publication"] != "") &
        (df["K"] > 0) &
        (df["n"] > 0)
    ].copy()

    # Recalculate t50 from K and n.
    df["t50_h"] = (
        0.5 / df["K"]
    ) ** (1 / df["n"])

    df["Release_Group"] = df["t50_h"].apply(
        classify_release
    )

    print("\nDATASET CHECK")
    print("-" * 45)

    print("Eligible records:", len(df))
    print(
        "Unique publications:",
        df["Publication"].nunique()
    )

    if len(df) != 472:
        raise ValueError(
            "Expected 472 eligible records. "
            "Investigate the input dataset."
        )

    return df


# ============================================================
# 4. PUBLICATION COVERAGE
# ============================================================

def publication_coverage(df):

    coverage = (
        df.groupby("Molecular_Structure")
        .agg(
            Record_Count=("Publication", "size"),
            Publication_Count=("Publication", "nunique")
        )
        .reset_index()
    )

    coverage["Records_per_Publication"] = (
        coverage["Record_Count"] /
        coverage["Publication_Count"]
    )

    coverage.to_csv(
        RESULTS_DIR /
        "KP_publication_coverage_v2.csv",
        index=False
    )

    print("\nPUBLICATION COVERAGE BY STRUCTURE")
    print("-" * 60)

    print(coverage.to_string(index=False))

    return coverage


# ============================================================
# 5. PREPARE PUBLICATION CLUSTERS
# ============================================================

def prepare_clusters(df):

    publications = sorted(
        df["Publication"].unique()
    )

    clusters = []

    for publication in publications:

        pub_data = df[
            df["Publication"] == publication
        ]

        cluster = {}

        for structure in MOLECULAR_ORDER:

            values = pub_data.loc[
                pub_data["Molecular_Structure"] == structure,
                "t50_h"
            ].to_numpy()

            if len(values) > 0:
                cluster[structure] = values

        clusters.append(cluster)

    return publications, clusters


# ============================================================
# 6. STRUCTURE-SPECIFIC PUBLICATION-LEVEL CLUSTER BOOTSTRAP
# ============================================================


def run_cluster_bootstrap(df):

    rng = np.random.default_rng(RANDOM_SEED)
    alpha = 1 - CONFIDENCE_LEVEL

    results = []
    iteration_results = []

    print("\n" + "=" * 70)
    print("STARTING STRUCTURE-SPECIFIC PUBLICATION BOOTSTRAP")
    print("=" * 70)

    for structure in MOLECULAR_ORDER:

        group = df[
            df["Molecular_Structure"] == structure
        ].copy()

        if group.empty:
            continue

        # Construct the sampling frame using only publications
        # that actually contain this molecular structure.
        publication_groups = [
            pub_group["t50_h"].to_numpy()
            for _, pub_group in group.groupby("Publication")
        ]

        n_publications = len(publication_groups)
        n_records = len(group)

        original = group["t50_h"].to_numpy()

        observed_median = np.median(original)

        observed_groups = np.array([
            classify_release(value)
            for value in original
        ])

        observed_burst = np.mean(
            observed_groups == "Burst"
        ) * 100

        observed_controlled = np.mean(
            observed_groups == "Controlled"
        ) * 100

        observed_sustained = np.mean(
            observed_groups == "Sustained"
        ) * 100

        bootstrap_medians = []
        bootstrap_burst = []
        bootstrap_controlled = []
        bootstrap_sustained = []

        for iteration in range(N_ITERATIONS):

            # Resample only publications contributing
            # to the current molecular structure.
            selected = rng.integers(
                0,
                n_publications,
                size=n_publications
            )

            selected_chunks = [
                publication_groups[index]
                for index in selected
            ]

            sample = np.concatenate(selected_chunks)

            bootstrap_medians.append(
                np.median(sample)
            )

            sample_groups = np.array([
                classify_release(value)
                for value in sample
            ])

            bootstrap_burst.append(
                np.mean(sample_groups == "Burst") * 100
            )

            bootstrap_controlled.append(
                np.mean(
                    sample_groups == "Controlled"
                ) * 100
            )

            bootstrap_sustained.append(
                np.mean(
                    sample_groups == "Sustained"
                ) * 100
            )

        bootstrap_medians = np.asarray(bootstrap_medians)
        bootstrap_burst = np.asarray(bootstrap_burst)
        bootstrap_controlled = np.asarray(bootstrap_controlled)
        bootstrap_sustained = np.asarray(bootstrap_sustained)

        median_ci = np.quantile(
            bootstrap_medians,
            [alpha / 2, 1 - alpha / 2]
        )

        burst_ci = np.quantile(
            bootstrap_burst,
            [alpha / 2, 1 - alpha / 2]
        )

        controlled_ci = np.quantile(
            bootstrap_controlled,
            [alpha / 2, 1 - alpha / 2]
        )

        sustained_ci = np.quantile(
            bootstrap_sustained,
            [alpha / 2, 1 - alpha / 2]
        )

        # Small numbers of publications cannot support
        # reliable cluster-level uncertainty estimates.
        warning = (
            "Very few publications; exploratory only"
            if n_publications < 5 else
            "Limited publication count; interpret cautiously"
            if n_publications < 10 else
            ""
        )

        results.append({

            "Molecular_Structure": structure,
            "Record_Count": n_records,
            "Publication_Count": n_publications,

            "Observed_Median_t50_h": observed_median,

            "Cluster_Bootstrap_Median_t50_h": (
                np.median(bootstrap_medians)
            ),

            "t50_CI95_Lower_h": median_ci[0],
            "t50_CI95_Upper_h": median_ci[1],

            "Observed_Burst_pct": observed_burst,
            "Bootstrap_Burst_pct": np.median(bootstrap_burst),
            "Burst_CI95_Lower": burst_ci[0],
            "Burst_CI95_Upper": burst_ci[1],

            "Observed_Controlled_pct": observed_controlled,
            "Bootstrap_Controlled_pct": (
                np.median(bootstrap_controlled)
            ),
            "Controlled_CI95_Lower": controlled_ci[0],
            "Controlled_CI95_Upper": controlled_ci[1],

            "Observed_Sustained_pct": observed_sustained,
            "Bootstrap_Sustained_pct": (
                np.median(bootstrap_sustained)
            ),
            "Sustained_CI95_Lower": sustained_ci[0],
            "Sustained_CI95_Upper": sustained_ci[1],

            "Valid_Iterations": N_ITERATIONS,
            "Publication_Count_Warning": warning
        })

        for i in range(N_ITERATIONS):

            iteration_results.append({

                "Molecular_Structure": structure,
                "Iteration": i + 1,

                "Median_t50_h": bootstrap_medians[i],
                "Burst_pct": bootstrap_burst[i],
                "Controlled_pct": bootstrap_controlled[i],
                "Sustained_pct": bootstrap_sustained[i]
            })

        print(
            f"{structure:16s} | "
            f"Records = {n_records:3d} | "
            f"Publications = {n_publications:2d} | "
            f"Iterations = {N_ITERATIONS:5d} | "
            f"Median t50 = "
            f"{np.median(bootstrap_medians):.6g} h"
        )

    summary = pd.DataFrame(results)
    iterations = pd.DataFrame(iteration_results)

    return summary, iterations



# ============================================================
# 7. COMPARE VERSION 1 VS VERSION 2.1
# ============================================================

def compare_versions(summary_v2):

    v1_file = (
        RESULTS_DIR /
        "KP_MC_group_summary_v1.csv"
    )

    if not v1_file.exists():

        print(
            "\nVersion 1 summary not found. "
            "Comparison skipped."
        )

        return None

    v1 = pd.read_csv(v1_file)

    comparison = summary_v2.merge(
        v1,
        on="Molecular_Structure",
        how="left",
        suffixes=("_V2", "_V1")
    )

    comparison["Median_t50_difference_V2_minus_V1"] = (
        comparison["Cluster_Bootstrap_Median_t50_h"] -
        comparison["MC_Median_t50_h"]
    )

    comparison["V1_CI_width_h"] = (
        comparison["t50_CI95_Upper_h_V1"] -
        comparison["t50_CI95_Lower_h_V1"]
    )

    comparison["V2_1_CI_width_h"] = (
        comparison["t50_CI95_Upper_h_V2"] -
        comparison["t50_CI95_Lower_h_V2"]
    )

    comparison.to_csv(
        RESULTS_DIR /
        "KP_MC_v1_v2_1_comparison.csv",
        index=False
    )

    print("\nVERSION 1 VS VERSION 2.1")
    print("-" * 65)

    print(
        comparison[
            [
                "Molecular_Structure",
                "MC_Median_t50_h",
                "Cluster_Bootstrap_Median_t50_h",
                "V1_CI_width_h",
                "V2_CI_width_h"
            ]
        ].to_string(index=False)
    )

    return comparison




# ============================================================
# 8. SAVE OUTPUTS
# ============================================================

def save_outputs(summary, iterations):

    summary_file = (
        RESULTS_DIR /
        "KP_MC_cluster_bootstrap_summary_v2_1.csv"
    )

    iterations_file = (
        RESULTS_DIR /
        "KP_MC_cluster_bootstrap_iterations_v2_1.csv"
    )

    summary.to_csv(summary_file, index=False)
    iterations.to_csv(iterations_file, index=False)

    print("\nVERSION 2.1 OUTPUT FILES SAVED")
    print("-" * 55)

    print(summary_file)
    print(iterations_file)




# ============================================================
# 9. VISUALISE VERSION 1 VS VERSION 2.1
# ============================================================

def generate_comparison_graph(comparison):

    if comparison is None:
        return

    structures = comparison[
        "Molecular_Structure"
    ].tolist()

    y = np.arange(len(structures))

    v1 = comparison[
        "MC_Median_t50_h"
    ].to_numpy()

    v2 = comparison[
        "Cluster_Bootstrap_Median_t50_h"
    ].to_numpy()

    v1_lower = comparison[
        "t50_CI95_Lower_h_V1"
    ].to_numpy()

    v1_upper = comparison[
        "t50_CI95_Upper_h_V1"
    ].to_numpy()

    v2_lower = comparison[
        "t50_CI95_Lower_h_V2"
    ].to_numpy()

    v2_upper = comparison[
        "t50_CI95_Upper_h_V2"
    ].to_numpy()

    fig, ax = plt.subplots(figsize=(11, 7))

    ax.errorbar(
        v1,
        y + 0.12,
        xerr=[
            v1 - v1_lower,
            v1_upper - v1
        ],
        fmt="o",
        capsize=4,
        label="Version 1: Record bootstrap"
    )

    ax.errorbar(
        v2,
        y - 0.12,
        xerr=[
            v2 - v2_lower,
            v2_upper - v2
        ],
        fmt="s",
        capsize=4,
        label="Version 2: Publication bootstrap"
    )

    ax.set_xscale("log")

    ax.set_yticks(y)
    ax.set_yticklabels(structures)

    ax.set_xlabel("Median t50 (hours), log scale")

    ax.set_title(
        "Individual-Record vs Publication-Level Bootstrap"
    )

    ax.legend()
    ax.grid(
        True,
        axis="x",
        which="both",
        linestyle="--",
        alpha=0.4
    )

    plt.tight_layout()

    graph_file = (
        FIGURES_DIR /
        "KP_MC_v1_v2_1_comparison.png"
    )

    plt.savefig(
        graph_file,
        dpi=300
    )

    plt.close()

    print("\nCOMPARISON GRAPH SAVED:")
    print(graph_file)


# ============================================================
# 10. MAIN EXECUTION
# ============================================================

def main():

    df = load_data()

    publication_coverage(df)

    summary, iterations = run_cluster_bootstrap(df)

    save_outputs(summary, iterations)

    comparison = compare_versions(summary)

    generate_comparison_graph(comparison)

    print("\n" + "=" * 70)
    print("VERSION 2.1 SIMULATION COMPLETED")
    print("=" * 70)

    print("\nFINAL PUBLICATION-LEVEL RESULTS")

    print(
        summary[
            [
                "Molecular_Structure",
                "Record_Count",
                "Publication_Count",
                "Cluster_Bootstrap_Median_t50_h",
                "t50_CI95_Lower_h",
                "t50_CI95_Upper_h",
                "Valid_Iterations"
            ]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    main()
