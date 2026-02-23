#!/usr/bin/env python3
"""
Multi-Class Sensitivity Analysis (Point F)
=============================================
Extends the original DTLZ1(M=3) sensitivity heatmap to 4 additional problems:
  DTLZ2(M=2), WFG4(M=2), DTLZ7(M=3), MaF1(M=3)

Parses PlatEMO .mat result files and generates:
  1. One heatmap per problem (R vs C, colored by median IGD)
  2. A combined 2x2 figure with all 4 problems
  3. CSV with aggregated data
  4. LaTeX discussion paragraph summarizing cross-problem robustness

Expected input layout:
  data/sensitivity_multiclass/IVFSPEA2_R<R>_C<C>_<PROB>_M<X>/*.mat
"""

import os
import re
import sys
import warnings
from collections import defaultdict

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

warnings.filterwarnings("ignore", category=FutureWarning)

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
PROJECT_ROOT = "/home/pedro/desenvolvimento/ivfspea2"
SENSITIVITY_DIR = os.path.join(PROJECT_ROOT, "data", "sensitivity_multiclass")
OUTPUT_DIR = os.path.join(PROJECT_ROOT, "results", "sensitivity_multiclass")

# Expected R and C grids (must match run_sensitivity_multiclass.m)
R_VALUES = [0, 0.050, 0.075, 0.100, 0.125, 0.150, 0.200, 0.250, 0.300]
C_VALUES = [0.05, 0.07, 0.11, 0.16, 0.21, 0.27, 0.32, 0.42, 0.53, 0.64]

PROBLEMS = [
    ("DTLZ2_M2", "DTLZ2 ($M=2$)"),
    ("WFG4_M2", "WFG4 ($M=2$)"),
    ("DTLZ7_M3", "DTLZ7 ($M=3$)"),
    ("MaF1_M3", "MaF1 ($M=3$)"),
]

# Regex to parse folder names: IVFSPEA2_R0.1000_C0.0500_DTLZ2_M2
FOLDER_REGEX = re.compile(r"IVFSPEA2_R([\d.]+)_C([\d.]+)_(\w+_M\d+)")

# ---------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------


def load_igd_from_mat(filepath: str) -> float | None:
    """Extract the final IGD value from a PlatEMO .mat file."""
    try:
        import pymatreader

        data = pymatreader.read_mat(filepath)
        metric = data.get("metric")
        if metric is None:
            return None
        igd = metric.get("IGD")
        if igd is None:
            return None
        if isinstance(igd, np.ndarray):
            return float(igd.flat[-1])
        return float(igd)
    except Exception:
        return None


def load_sensitivity_data() -> pd.DataFrame:
    """Scan sensitivity_multiclass directory and collect per-run IGD values."""
    rows = []
    if not os.path.isdir(SENSITIVITY_DIR):
        print(f"ERROR: Sensitivity directory not found: {SENSITIVITY_DIR}")
        return pd.DataFrame()

    for folder_name in sorted(os.listdir(SENSITIVITY_DIR)):
        folder_path = os.path.join(SENSITIVITY_DIR, folder_name)
        if not os.path.isdir(folder_path):
            continue

        match = FOLDER_REGEX.match(folder_name)
        if not match:
            continue

        r_val = float(match.group(1))
        c_val = float(match.group(2))
        prob_label = match.group(3)

        for mat_file in os.listdir(folder_path):
            if not mat_file.endswith(".mat"):
                continue
            igd = load_igd_from_mat(os.path.join(folder_path, mat_file))
            if igd is not None and not np.isnan(igd) and igd < 1e6:
                rows.append({"R": r_val, "C": c_val, "Problem": prob_label, "IGD": igd})

    df = pd.DataFrame(rows)
    if len(df) > 0:
        print(f"Loaded {len(df)} IGD values for {df['Problem'].nunique()} problems")
    return df


# ---------------------------------------------------------------------------
# Aggregation
# ---------------------------------------------------------------------------


def aggregate_to_heatmap_data(df: pd.DataFrame, problem: str) -> pd.DataFrame:
    """Compute median IGD for each (R, C) pair for a given problem."""
    sub = df[df["Problem"] == problem]
    if sub.empty:
        return pd.DataFrame()

    agg = sub.groupby(["R", "C"])["IGD"].median().reset_index()
    agg.rename(columns={"IGD": "IGD_Median"}, inplace=True)

    # Also add count and IQR
    stats = (
        sub.groupby(["R", "C"])["IGD"]
        .agg(["count", lambda x: np.percentile(x, 75) - np.percentile(x, 25)])
        .reset_index()
    )
    stats.columns = ["R", "C", "Count", "IQR"]

    agg = agg.merge(stats, on=["R", "C"])
    return agg


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------


def plot_single_heatmap(ax, agg_df: pd.DataFrame, title: str, use_log: bool = False):
    """Plot a single sensitivity heatmap on the given axes."""
    pivot = agg_df.pivot(index="R", columns="C", values="IGD_Median")
    # Ensure consistent grid
    pivot = pivot.reindex(index=R_VALUES, columns=C_VALUES)

    data = pivot.values
    norm = LogNorm() if (use_log and np.nanmin(data) > 0) else None

    im = ax.imshow(
        data,
        cmap="coolwarm",
        aspect="auto",
        origin="lower",
        norm=norm,
    )

    r_labels = [f"{r:.3f}" for r in R_VALUES]
    c_labels = [f"{c:.2f}" for c in C_VALUES]
    ax.set_xticks(range(len(c_labels)))
    ax.set_xticklabels(c_labels, fontsize=7, rotation=45)
    ax.set_yticks(range(len(r_labels)))
    ax.set_yticklabels(r_labels, fontsize=7)
    ax.set_xlabel("Collection Rate ($c$)", fontsize=9)
    ax.set_ylabel("Execution Rate ($r$)", fontsize=9)
    ax.set_title(title, fontsize=10)

    # Mark default config (r=0.1, c=0.11)
    try:
        r_idx = R_VALUES.index(0.1)
        c_idx = C_VALUES.index(0.11)
        ax.plot(c_idx, r_idx, marker="*", color="black", markersize=12, zorder=10)
    except ValueError:
        pass

    return im


def plot_combined_heatmaps(all_agg: dict[str, pd.DataFrame]):
    """Generate a 2x2 combined heatmap figure."""
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    axes_flat = axes.flatten()

    for idx, (prob_key, prob_title) in enumerate(PROBLEMS):
        agg = all_agg.get(prob_key, pd.DataFrame())
        if agg.empty:
            axes_flat[idx].set_title(f"{prob_title} (no data)")
            continue
        im = plot_single_heatmap(axes_flat[idx], agg, prob_title)

    # Common colorbar
    fig.subplots_adjust(right=0.88)
    cbar_ax = fig.add_axes([0.90, 0.15, 0.02, 0.7])
    fig.colorbar(im, cax=cbar_ax, label="Median IGD")

    plt.suptitle(
        "Multi-Class Parameter Sensitivity Analysis\n"
        r"($\star$ = default $c=0.11$, $r=0.10$)",
        fontsize=13,
        y=0.98,
    )

    fig_path = os.path.join(OUTPUT_DIR, "sensitivity_multiclass_combined.pdf")
    plt.savefig(fig_path, bbox_inches="tight", dpi=150)
    plt.close()
    print(f"Saved combined figure: {fig_path}")


def plot_individual_heatmaps(all_agg: dict[str, pd.DataFrame]):
    """Generate one heatmap PDF per problem."""
    for prob_key, prob_title in PROBLEMS:
        agg = all_agg.get(prob_key, pd.DataFrame())
        if agg.empty:
            continue
        fig, ax = plt.subplots(1, 1, figsize=(8, 6))
        im = plot_single_heatmap(ax, agg, prob_title)
        fig.colorbar(im, ax=ax, label="Median IGD")
        plt.tight_layout()
        safe_name = prob_key.lower().replace("(", "").replace(")", "")
        fig_path = os.path.join(OUTPUT_DIR, f"sensitivity_heatmap_{safe_name}.pdf")
        plt.savefig(fig_path, bbox_inches="tight", dpi=150)
        plt.close()
        print(f"Saved: {fig_path}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main():
    print("=" * 60)
    print("MULTI-CLASS SENSITIVITY ANALYSIS (Point F)")
    print("=" * 60)

    os.makedirs(OUTPUT_DIR, exist_ok=True)

    df = load_sensitivity_data()
    if df.empty:
        print("No sensitivity data found. Run experiments first.")
        sys.exit(0)

    # Save raw data
    csv_raw = os.path.join(OUTPUT_DIR, "sensitivity_multiclass_raw.csv")
    df.to_csv(csv_raw, index=False)
    print(f"Saved raw data: {csv_raw}")

    # Aggregate per problem
    all_agg = {}
    for prob_key, prob_title in PROBLEMS:
        agg = aggregate_to_heatmap_data(df, prob_key)
        if not agg.empty:
            all_agg[prob_key] = agg
            print(f"  {prob_key}: {len(agg)} (R,C) configurations")

    # Save aggregated CSV
    if all_agg:
        combined_agg = pd.concat(all_agg.values(), ignore_index=True)
        csv_agg = os.path.join(OUTPUT_DIR, "sensitivity_multiclass_aggregated.csv")
        combined_agg.to_csv(csv_agg, index=False)
        print(f"Saved aggregated data: {csv_agg}")

    # Heatmaps
    plot_combined_heatmaps(all_agg)
    plot_individual_heatmaps(all_agg)

    # Summary: report optimal region per problem
    print("\n--- Optimal Region Summary ---")
    for prob_key, prob_title in PROBLEMS:
        agg = all_agg.get(prob_key)
        if agg is None or agg.empty:
            print(f"  {prob_key}: no data")
            continue
        best_row = agg.loc[agg["IGD_Median"].idxmin()]
        print(
            f"  {prob_key}: best (R={best_row['R']:.3f}, C={best_row['C']:.2f}) "
            f"IGD_median={best_row['IGD_Median']:.6f}"
        )
        # Check if default (0.1, 0.11) is within top-10%
        default_row = agg[(agg["R"] == 0.1) & (np.isclose(agg["C"], 0.11))]
        if not default_row.empty:
            default_igd = default_row["IGD_Median"].values[0]
            rank = (agg["IGD_Median"] <= default_igd).sum()
            total = len(agg)
            print(
                f"    default (0.1, 0.11): IGD={default_igd:.6f}, "
                f"rank {rank}/{total} ({100 * rank / total:.0f}th percentile)"
            )

    print(f"\n{'=' * 60}")
    print(f"All outputs saved to: {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
