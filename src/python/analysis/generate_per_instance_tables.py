#!/usr/bin/env python3
"""
Generate Per-Instance IGD Tables with Statistical Tests
=========================================================
Produces LaTeX-ready tables showing median (IQR) IGD values per problem
instance, with Wilcoxon rank-sum statistical indicators (+/-/=) and
bold-face best values.

Designed to address Point H of the review: full auditability of results.

Inputs:
  - data/processed/todas_metricas_consolidado.csv  (existing 7 algorithms)
  - data/modern_baselines/ (new AGE-MOEA-II, AR-MOEA .mat files, if available)
  - data/engineering/ (RWMOP9 results, if available)

Outputs:
  - results/tables/igd_per_instance_M2.tex
  - results/tables/igd_per_instance_M3.tex
  - results/tables/igd_per_instance_M2.csv
  - results/tables/igd_per_instance_M3.csv
"""

import os
import sys
import warnings
import re

import numpy as np
import pandas as pd
from scipy.stats import rankdata, mannwhitneyu

warnings.filterwarnings("ignore", category=FutureWarning)

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", "..", ".."))
DATA_PATH = os.path.join(
    PROJECT_ROOT, "data", "processed", "todas_metricas_consolidado.csv"
)
MODERN_BL_DIR = os.path.join(PROJECT_ROOT, "data", "modern_baselines")
ENGINEERING_DIR = os.path.join(PROJECT_ROOT, "data", "engineering")
OUTPUT_DIR = os.path.join(PROJECT_ROOT, "results", "tables")

# Algorithm ordering and display names
ALGORITHMS_CORE = [
    "IVFSPEA2V2",
    "SPEA2",
    "MFOSPEA2",
    "SPEA2SDE",
    "NSGAII",
    "NSGAIII",
    "MOEAD",
]
ALGORITHMS_NEW = ["AGEMOEAII", "ARMOEA"]

ALGO_DISPLAY = {
    "IVFSPEA2V2": "IVF/SPEA2",
    "SPEA2": "SPEA2",
    "MFOSPEA2": "MFO-SPEA2",
    "SPEA2SDE": "SPEA2+SDE",
    "NSGAII": "NSGA-II",
    "NSGAIII": "NSGA-III",
    "MOEAD": "MOEA/D",
    "AGEMOEAII": "AGE-II",
    "ARMOEA": "AR-MOEA",
}

# Problem ordering by suite
SUITE_ORDER = {"ZDT": 0, "DTLZ": 1, "WFG": 2, "MaF": 3, "RWMOP": 4}

ALPHA = 0.05  # Significance level for Wilcoxon test


# ---------------------------------------------------------------------------
# Utility functions
# ---------------------------------------------------------------------------
def suite_sort_key(problem_name: str) -> tuple:
    """Generate a sort key for problem names (suite order, then numeric)."""
    for prefix, order in SUITE_ORDER.items():
        if problem_name.startswith(prefix):
            num_str = problem_name[len(prefix) :]
            try:
                num = int(num_str)
            except ValueError:
                num = 0
            return (order, num)
    return (99, 0)


def format_sci_compact(median_val: float, iqr_val: float) -> str:
    """Format median(IQR) in compact scientific notation for LaTeX."""
    if pd.isna(median_val) or pd.isna(iqr_val):
        return "---"
    if median_val == 0:
        return "0.00(0.00)e+0"
    exp = int(np.floor(np.log10(abs(median_val))))
    m = median_val / (10**exp)
    i = iqr_val / (10**exp)
    return f"{m:.2f}({i:.2f})e{exp:+d}"


def wilcoxon_test(x: np.ndarray, y: np.ndarray, alpha: float = ALPHA) -> str:
    """
    Two-sided Wilcoxon rank-sum (Mann-Whitney U) test.
    Returns '+' if x is significantly better (lower) than y,
            '-' if x is significantly worse,
            '=' if no significant difference.
    """
    x = x[~np.isnan(x)]
    y = y[~np.isnan(y)]
    if len(x) < 3 or len(y) < 3:
        return "="
    try:
        _, p_value = mannwhitneyu(x, y, alternative="two-sided")
        if p_value < alpha:
            if np.median(x) < np.median(y):
                return "+"
            else:
                return "-"
        return "="
    except Exception:
        return "="


def load_mat_igd_values(mat_dir: str) -> pd.DataFrame:
    """
    Load IGD values from PlatEMO .mat result files.
    Returns DataFrame with columns: Algoritmo, Problema, M, D, IGD
    """
    try:
        from scipy.io import loadmat
    except ImportError:
        print("WARNING: scipy not available, cannot load .mat files")
        return pd.DataFrame()

    rows = []
    if not os.path.isdir(mat_dir):
        return pd.DataFrame()

    for folder_name in os.listdir(mat_dir):
        folder_path = os.path.join(mat_dir, folder_name)
        if not os.path.isdir(folder_path):
            continue

        # Parse folder name: ALGO_PROBLEM_MX
        parts = folder_name.split("_")
        if len(parts) < 3:
            continue

        algo_name = parts[0]
        prob_name = parts[1]
        m_str = parts[2] if len(parts) > 2 else "M2"
        m_val = int(m_str.replace("M", ""))

        for mat_file in os.listdir(folder_path):
            if not mat_file.endswith(".mat"):
                continue
            mat_path = os.path.join(folder_path, mat_file)
            try:
                data = loadmat(mat_path)
                # PlatEMO stores metrics in 'metric' or 'result' variable
                if "metric" in data:
                    metric = data["metric"]
                    if hasattr(metric, "item"):
                        metric = metric.item()
                    # Try to extract IGD
                    if isinstance(metric, dict) and "IGD" in metric:
                        igd_values = metric["IGD"].flatten()
                        igd_final = igd_values[-1]  # Last generation
                    else:
                        continue
                elif "result" in data:
                    result = data["result"]
                    if hasattr(result, "shape") and len(result.shape) >= 2:
                        igd_final = result[-1, -1]  # Last entry
                    else:
                        continue
                else:
                    continue

                rows.append(
                    {
                        "Algoritmo": algo_name,
                        "Problema": prob_name,
                        "M": f"M{m_val}",
                        "D": 0,  # Will be filled later if needed
                        "IGD": float(igd_final),
                    }
                )
            except Exception as e:
                print(f"  WARNING: Failed to load {mat_path}: {e}")
                continue

    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Main computation
# ---------------------------------------------------------------------------
def compute_per_instance_table(
    df: pd.DataFrame, m_filter: str, algorithms: list
) -> pd.DataFrame:
    """
    Compute per-instance statistics table.
    Returns DataFrame with one row per problem, columns for each algorithm's
    median, IQR, and Wilcoxon indicator vs IVF/SPEA2.
    """
    subset = df[df["M"] == m_filter].copy()
    problems = sorted(subset["Problema"].unique(), key=suite_sort_key)

    results = []
    for prob in problems:
        prob_data = subset[subset["Problema"] == prob]
        row = {"Problema": prob}

        # Get D value
        d_vals = prob_data["D"].unique()
        if len(d_vals) > 0:
            d_raw = d_vals[0]
            if isinstance(d_raw, str):
                m = re.search(r"\d+", d_raw)
                row["D"] = int(m.group()) if m else 0
            else:
                row["D"] = int(d_raw)
        else:
            row["D"] = 0

        # Get IVF/SPEA2 data for comparison
        ivf_data = (
            prob_data[prob_data["Algoritmo"] == "IVFSPEA2V2"]["IGD"].dropna().values
        )

        for algo in algorithms:
            algo_data = prob_data[prob_data["Algoritmo"] == algo]["IGD"].dropna().values

            if len(algo_data) > 0:
                median_val = np.median(algo_data)
                q25 = np.percentile(algo_data, 25)
                q75 = np.percentile(algo_data, 75)
                iqr_val = q75 - q25

                row[f"{algo}_median"] = median_val
                row[f"{algo}_iqr"] = iqr_val
                row[f"{algo}_formatted"] = format_sci_compact(median_val, iqr_val)

                # Wilcoxon test vs IVF/SPEA2
                if algo != "IVFSPEA2V2" and len(ivf_data) > 0:
                    # Test: is IVF better than algo?
                    indicator = wilcoxon_test(ivf_data, algo_data)
                    row[f"{algo}_indicator"] = indicator
                else:
                    row[f"{algo}_indicator"] = ""
            else:
                row[f"{algo}_median"] = np.nan
                row[f"{algo}_iqr"] = np.nan
                row[f"{algo}_formatted"] = "---"
                row[f"{algo}_indicator"] = ""

        # Determine best algorithm (lowest median)
        medians = {
            algo: row.get(f"{algo}_median", np.inf)
            for algo in algorithms
            if not pd.isna(row.get(f"{algo}_median", np.nan))
        }
        if medians:
            best_algo = min(medians, key=medians.get)
            row["best_algo"] = best_algo
        else:
            row["best_algo"] = ""

        results.append(row)

    return pd.DataFrame(results)


def generate_latex_table(
    table_df: pd.DataFrame, m_filter: str, algorithms: list
) -> str:
    """Generate a LaTeX longtable for the manuscript."""
    n_algo = len(algorithms)
    col_spec = "ll" + "r" * n_algo

    lines = []
    lines.append(r"\begin{longtable}{" + col_spec + "}")
    lines.append(
        r"\caption{Median IGD (IQR) across all "
        + m_filter
        + r" instances over 100 independent runs. "
        r"Symbols indicate Wilcoxon rank-sum test ($\alpha=0.05$) "
        r"of IVF/SPEA2 vs.\ each baseline: "
        r"$+$ (IVF/SPEA2 significantly better), "
        r"$-$ (significantly worse), "
        r"$\approx$ (no significant difference). "
        r"Best median per instance in \textbf{bold}.}"
    )
    lines.append(r"\label{tab:igd_per_instance_" + m_filter.lower() + "}" + r"\\")
    lines.append(r"\toprule")

    # Header
    header_parts = ["Problem", "$D$"]
    for algo in algorithms:
        header_parts.append(ALGO_DISPLAY.get(algo, algo))
    lines.append(" & ".join(header_parts) + r" \\")
    lines.append(r"\midrule")
    lines.append(r"\endfirsthead")

    # Continuation header
    lines.append(
        r"\multicolumn{"
        + str(n_algo + 2)
        + r"}{c}{{\textit{Continued from previous page}}} \\"
    )
    lines.append(r"\toprule")
    lines.append(" & ".join(header_parts) + r" \\")
    lines.append(r"\midrule")
    lines.append(r"\endhead")

    lines.append(r"\midrule")
    lines.append(
        r"\multicolumn{"
        + str(n_algo + 2)
        + r"}{r}{{\textit{Continued on next page}}} \\"
    )
    lines.append(r"\endfoot")
    lines.append(r"\botrule")
    lines.append(r"\endlastfoot")

    # Data rows
    current_suite = None
    for _, row in table_df.iterrows():
        prob = row["Problema"]
        suite = next((k for k in SUITE_ORDER if prob.startswith(k)), "Other")
        if suite != current_suite:
            if current_suite is not None:
                lines.append(r"\midrule")
            current_suite = suite

        parts = [prob, str(int(row["D"]))]
        for algo in algorithms:
            formatted = row.get(f"{algo}_formatted", "---")
            indicator = row.get(f"{algo}_indicator", "")

            # Bold if best
            if row.get("best_algo") == algo:
                cell = r"\textbf{" + formatted + "}"
            else:
                cell = formatted

            # Add indicator
            if indicator == "+":
                cell += r"$^{+}$"
            elif indicator == "-":
                cell += r"$^{-}$"
            elif indicator == "=":
                cell += r"$^{\approx}$"

            parts.append(cell)

        lines.append(" & ".join(parts) + r" \\")

    # Summary row: count wins/ties/losses
    lines.append(r"\midrule")
    summary_parts = [r"\multicolumn{2}{l}{$+/\approx/-$}"]
    for algo in algorithms:
        if algo == "IVFSPEA2V2":
            summary_parts.append("---")
        else:
            indicators = table_df[f"{algo}_indicator"].tolist()
            wins = indicators.count("+")
            ties = indicators.count("=")
            losses = indicators.count("-")
            summary_parts.append(f"{wins}/{ties}/{losses}")
    lines.append(" & ".join(summary_parts) + r" \\")

    lines.append(r"\end{longtable}")

    return "\n".join(lines)


def compute_summary_table(table_df: pd.DataFrame, algorithms: list) -> dict:
    """Compute aggregate wins/ties/losses summary."""
    summary = {}
    for algo in algorithms:
        if algo == "IVFSPEA2V2":
            continue
        indicators = table_df[f"{algo}_indicator"].tolist()
        summary[algo] = {
            "wins": indicators.count("+"),
            "ties": indicators.count("="),
            "losses": indicators.count("-"),
        }
    return summary


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    print("=" * 70)
    print("Per-Instance IGD Table Generator (Point H)")
    print("=" * 70)

    # Load existing data
    if not os.path.exists(DATA_PATH):
        print(f"ERROR: Data file not found: {DATA_PATH}")
        sys.exit(1)

    df = pd.read_csv(DATA_PATH)
    print(f"Loaded {len(df)} rows from consolidated data")
    print(f"Algorithms: {sorted(df['Algoritmo'].unique())}")
    print(f"M values: {sorted(df['M'].unique())}")

    # Try to load modern baseline data
    if os.path.isdir(MODERN_BL_DIR):
        print(f"\nLoading modern baseline data from {MODERN_BL_DIR}...")
        new_data = load_mat_igd_values(MODERN_BL_DIR)
        if len(new_data) > 0:
            df = pd.concat([df, new_data], ignore_index=True)
            print(f"  Added {len(new_data)} rows from modern baselines")
    else:
        print(f"\nModern baselines not yet available at {MODERN_BL_DIR}")

    # Determine available algorithms
    available_algos = set(df["Algoritmo"].unique())
    algorithms = [a for a in ALGORITHMS_CORE + ALGORITHMS_NEW if a in available_algos]
    print(f"\nAlgorithms for tables: {algorithms}")

    # Generate tables
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    for m_val in sorted(df["M"].unique()):
        print(f"\n--- Generating table for {m_val} ---")

        table_df = compute_per_instance_table(df, m_val, algorithms)

        if len(table_df) == 0:
            print(f"  No data for {m_val}, skipping")
            continue

        # Save CSV
        csv_path = os.path.join(OUTPUT_DIR, f"igd_per_instance_{m_val}.csv")
        table_df.to_csv(csv_path, index=False)
        print(f"  Saved CSV: {csv_path}")

        # Generate LaTeX
        latex = generate_latex_table(table_df, m_val, algorithms)
        tex_path = os.path.join(OUTPUT_DIR, f"igd_per_instance_{m_val}.tex")
        with open(tex_path, "w") as f:
            f.write(latex)
        print(f"  Saved LaTeX: {tex_path}")

        # Print summary
        summary = compute_summary_table(table_df, algorithms)
        print(f"\n  Summary for {m_val} (IVF/SPEA2 vs baselines):")
        for algo, counts in summary.items():
            display = ALGO_DISPLAY.get(algo, algo)
            print(
                f"    vs {display:12s}: {counts['wins']}+ / {counts['ties']}= / {counts['losses']}-"
            )

    print(f"\n{'=' * 70}")
    print(f"All tables saved to: {OUTPUT_DIR}")
    print(f"{'=' * 70}")


if __name__ == "__main__":
    main()
