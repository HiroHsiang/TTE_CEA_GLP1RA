"""Build Figure 2 multi-panel image for the T1 TTE-CEA manuscript.

Inputs:
  analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_cea_abs_effect_km_by_quarter.csv
  analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_cea_joint_qaly_cost_bootstrap_replicates.csv
  analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_cea_ceac_wtp_2025_curve.csv

Outputs:
  manuscript/figures/figure2_key_12m_results.png
  analysis/07_t1_glp1ra_vs_sglt2i/outputs/figures/figure2_key_12m_results.png
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent
TABLE_DIR = REPO / "analysis" / "07_t1_glp1ra_vs_sglt2i" / "outputs" / "tables"
FIG_DIR = REPO / "analysis" / "07_t1_glp1ra_vs_sglt2i" / "outputs" / "figures"
OUT_DIR = ROOT / "figures"

CIF_CSV = TABLE_DIR / "t1_cea_abs_effect_km_by_quarter.csv"
BOOT_CSV = TABLE_DIR / "t1_cea_joint_qaly_cost_bootstrap_replicates.csv"
CEAC_CSV = TABLE_DIR / "t1_cea_ceac_wtp_2025_curve.csv"
OUTFILE = OUT_DIR / "figure2_key_12m_results.png"
OUTFILE_ANALYSIS = FIG_DIR / "figure2_key_12m_results.png"

GDP_PER_CAPITA = 99665
USD_CNY_2025 = 7.1874
WTP_VALUES = [GDP_PER_CAPITA, 2 * GDP_PER_CAPITA, 3 * GDP_PER_CAPITA]
COLORS = {
    "primary_disease_relevant_total": "#1f77b4",
    "all_cause_total": "#d95f02",
}
LABELS = {
    "primary_disease_relevant_total": "Primary disease-relevant",
    "all_cause_total": "All-cause",
}


def read_cif_rows() -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with CIF_CSV.open("r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            if (
                row.get("outcome_name") == "recurrent_ischemic_stroke"
                and row.get("horizon_months") == "12"
            ):
                rows.append(row)
    if not rows:
        raise RuntimeError(f"No recurrent_ischemic_stroke 12-month rows found in {CIF_CSV}")
    return rows


def make_panel_a(ax) -> None:
    rows = read_cif_rows()
    palette = {"GLP1RA": "#1f77b4", "SGLT2I": "#d62728"}
    labels = {"GLP1RA": "GLP-1RA", "SGLT2I": "SGLT2i"}

    for exposure in ["GLP1RA", "SGLT2I"]:
        arm = sorted(
            [r for r in rows if r.get("exposure_f") == exposure],
            key=lambda r: int(r["quarter"]),
        )
        x = [0] + [3 * int(r["quarter"]) for r in arm]
        y = [0.0] + [100 * float(r["cumulative_incidence"]) for r in arm]
        ax.step(x, y, where="post", color=palette[exposure], linewidth=2.2, label=labels[exposure])
        ax.scatter(x[1:], y[1:], color=palette[exposure], s=18, zorder=3)

    ax.set_xlim(0, 12)
    ax.set_ylim(0, 42)
    ax.set_xticks([0, 3, 6, 9, 12])
    ax.set_xlabel("Months since time zero")
    ax.set_ylabel("Cumulative incidence (%)")
    ax.set_title("A. Recurrent ischemic stroke", loc="left", fontweight="bold")
    ax.grid(axis="y", color="#d9d9d9", linewidth=0.8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(frameon=False, loc="upper left")


def read_boot_rows() -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with BOOT_CSV.open("r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            if (
                row.get("cost_name") in COLORS
                and row.get("horizon_months") == "12"
                and float(row.get("discount_rate", "nan")) == 0
                and row.get("error") in ("", "NA", None)
            ):
                rows.append(row)
    if not rows:
        raise RuntimeError(f"No 12-month bootstrap rows found in {BOOT_CSV}")
    return rows


def make_panel_b(ax) -> None:
    rows = read_boot_rows()
    for cost_name in ["all_cause_total", "primary_disease_relevant_total"]:
        arm = [r for r in rows if r.get("cost_name") == cost_name]
        x = [float(r["incremental_qaly_glp1ra_minus_sglt2i"]) for r in arm]
        y = [float(r["incremental_cost_glp1ra_minus_sglt2i"]) / USD_CNY_2025 for r in arm]
        ax.scatter(
            x,
            y,
            s=8,
            alpha=0.28,
            color=COLORS[cost_name],
            label=LABELS[cost_name],
            linewidths=0,
        )
        x_med = sorted(x)[len(x) // 2]
        y_med = sorted(y)[len(y) // 2]
        ax.scatter([x_med], [y_med], s=42, color=COLORS[cost_name], edgecolor="black", zorder=5)

    ax.axhline(0, color="#666666", linewidth=0.8)
    ax.axvline(0, color="#666666", linewidth=0.8)
    x_line = [0, 0.03]
    for wtp, style in zip(WTP_VALUES, [":", "--", "-."]):
        ax.plot(
            x_line,
            [(wtp / USD_CNY_2025) * v for v in x_line],
            color="#333333",
            linestyle=style,
            linewidth=1,
        )
    ax.set_xlim(-0.002, 0.032)
    ax.set_ylim(-5400, 1800)
    ax.set_xlabel("Incremental QALYs")
    ax.set_ylabel("Incremental cost (USD)")
    ax.set_title("B. Cost-effectiveness plane", loc="left", fontweight="bold")
    ax.grid(color="#eeeeee", linewidth=0.7)
    ax.legend(frameon=False, loc="lower left", fontsize=8)


def read_ceac_rows() -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with CEAC_CSV.open("r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            if (
                row.get("cost_name") in COLORS
                and row.get("horizon_months") == "12"
                and float(row.get("discount_rate", "nan")) == 0
            ):
                rows.append(row)
    if not rows:
        raise RuntimeError(f"No 12-month CEAC rows found in {CEAC_CSV}")
    return rows


def make_panel_c(ax) -> None:
    rows = read_ceac_rows()
    for cost_name in ["all_cause_total", "primary_disease_relevant_total"]:
        arm = sorted(
            [r for r in rows if r.get("cost_name") == cost_name],
            key=lambda r: float(r["wtp_rmb_per_qaly"]),
        )
        x = [float(r["wtp_rmb_per_qaly"]) / GDP_PER_CAPITA for r in arm]
        y = [100 * float(r["probability_cost_effective"]) for r in arm]
        ax.plot(x, y, color=COLORS[cost_name], linewidth=2.2, label=LABELS[cost_name])

    for mult in [1, 2, 3]:
        ax.axvline(mult, color="#555555", linestyle="--", linewidth=0.9)
        ax.text(mult + 0.03, 5, f"{mult}x GDP", rotation=90, va="bottom", ha="left", fontsize=8)
    ax.set_xlim(0, 5)
    ax.set_ylim(-2, 102)
    ax.set_xlabel("Willingness-to-pay threshold (x 2025 GDP per capita)")
    ax.set_ylabel("Probability cost-effective (%)")
    ax.set_title("C. Cost-effectiveness acceptability", loc="left", fontweight="bold")
    ax.grid(axis="y", color="#eeeeee", linewidth=0.7)
    ax.legend(frameon=False, loc="lower right", fontsize=8)


def combine_panels() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 4.8), dpi=220)
    make_panel_a(axes[0])
    make_panel_b(axes[1])
    make_panel_c(axes[2])
    fig.tight_layout(w_pad=2.0)
    fig.savefig(OUTFILE, bbox_inches="tight")
    fig.savefig(OUTFILE_ANALYSIS, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    combine_panels()
    print(f"Wrote {OUTFILE}")
    print(f"Wrote {OUTFILE_ANALYSIS}")
