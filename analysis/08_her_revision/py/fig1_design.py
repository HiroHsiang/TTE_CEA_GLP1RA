"""HER revision -- Figure 1: design diagram of the emulated target trial (schematic, not to scale).

Time zero (day 0) = first GLP-1RA or SGLT2i dispensing within 30 days after discharge from the
index acute ischemic stroke hospitalization; k = days from discharge to first dispensing.
Output: analysis/08_her_revision/outputs/figures/Figure1.{png,pdf,svg}
Run from the worktree root: python analysis/08_her_revision/py/fig1_design.py
"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "analysis/08_her_revision/outputs/figures"
OUT.mkdir(parents=True, exist_ok=True)
bt = {r["variable"]: r for r in csv.DictReader(open(
    ROOT / "analysis/08_her_revision/outputs/tables/clin_primary_baseline_table.csv", encoding="utf-8"))}
d2t = bt["discharge_to_t0_days"]

# schematic x positions (not to scale)
X_BASE0, X_ADM, X_DIS, X_T0, X_WIN, X_12, X_24 = 0.3, 3.45, 5.05, 6.2, 7.05, 9.55, 11.35
C_BASE, BG_BASE = "#1a5276", "#d6eaf8"
C_IDX, BG_IDX = "#6c3483", "#e8daef"
C_ELIG, BG_ELIG = "#922b21", "#fadbd8"
C_FU, BG_FU = "#1e8449", "#d5f5e3"
C_TXT = "#2c3e50"

fig, ax = plt.subplots(figsize=(13, 7.2))
ax.set_xlim(0, 11.8)
ax.set_ylim(-2.45, 8.7)
ax.axis("off")


def bar(x0, x1, y, text, fc, ec, h=0.56, fs=8.0):
    ax.add_patch(FancyBboxPatch((x0, y - h / 2), x1 - x0, h, boxstyle="round,pad=0.02,rounding_size=0.08",
                                linewidth=1.2, facecolor=fc, edgecolor=ec, zorder=3))
    ax.text((x0 + x1) / 2, y, text, ha="center", va="center", fontsize=fs, color=C_TXT, zorder=4,
            linespacing=1.25)


# time zero
ax.plot([X_T0, X_T0], [-0.55, 8.0], color="#c0392b", lw=1.6, ls="--", zorder=1)
ax.text(X_T0, 8.35, "Day 0 = time zero: first GLP-1RA or SGLT2i dispensing", ha="center", va="center",
        fontsize=9.5, fontweight="bold", color="#c0392b")

# baseline windows (left of discharge)
bar(X_BASE0, X_DIS, 7.25, "Eligibility: acute ischemic stroke with type 2 diabetes;\nadult; 12 months of baseline observability",
    BG_BASE, C_BASE, h=0.72)
bar(X_BASE0, X_DIS, 6.3, "Washout: no GLP-1RA or SGLT2i dispensing (new users)", BG_BASE, C_BASE)
bar(X_BASE0, X_DIS, 5.35, "Covariates: demographics, comorbidities, medications,\nhealth-care use; Medical Intensity Index",
    BG_BASE, C_BASE, h=0.72)
bar(X_ADM, X_DIS, 4.4, "Index stroke hospitalization*", BG_IDX, C_IDX)
bar(X_DIS, X_WIN, 3.5, "Initiation window (30 days)", BG_ELIG, C_ELIG)
bar(X_DIS, X_DIS + 1.0, 2.6, "Clean period\n(7 days)†", BG_IDX, C_IDX, h=0.72, fs=7.8)

# follow-up note (upper right, empty area)
ax.text(X_T0 + 0.3, 6.3,
        "Follow-up for outcomes, costs and QALYs starts at day 0.\n"
        "Treatment policy: no censoring for later add-on, switching\n"
        "or discontinuation. Censoring at 31 December 2024 or loss\n"
        "of claims observability, handled by IPCW.",
        ha="left", va="center", fontsize=8.4, color=C_TXT, zorder=4,
        bbox=dict(boxstyle="round,pad=0.45", facecolor="white", edgecolor=C_FU, lw=1.1))

# eligibility at time zero
ax.add_patch(Polygon([[X_T0, 1.95], [X_T0 + 0.15, 1.72], [X_T0, 1.49], [X_T0 - 0.15, 1.72]], closed=True,
                     facecolor=C_ELIG, edgecolor=C_ELIG, zorder=5))
ax.text(X_T0 + 0.3, 1.72,
        "Eligible at day 0: alive and observable; no outcome event on or before day 0;\n"
        "a single class dispensed on day 0. Arm = first dispensed class.",
        ha="left", va="center", fontsize=8.4, color=C_TXT)

# follow-up horizons
bar(X_T0, X_12, 0.8, "Primary horizon: 12 months", BG_FU, C_FU, fs=8.6)
bar(X_T0, X_24, 0.05, "Extended horizon: 24 months (costs and QALYs discounted at 4.5% per year)", BG_FU, C_FU, fs=8.6)

# axis
ax.annotate("", xy=(11.7, -0.6), xytext=(0.15, -0.6),
            arrowprops=dict(arrowstyle="-|>", color=C_TXT, lw=1.2, mutation_scale=12))
ticks = [(X_BASE0, "Day −(365 + k)"), (X_ADM, "Index\nadmission"), (X_DIS, "Day −k\n(discharge)"),
         (X_T0, "Day 0"), (X_WIN, "Day 30 − k"), (X_12, "Day 365"), (X_24, "Day 730")]
for x, lab in ticks:
    ax.plot([x, x], [-0.67, -0.53], color=C_TXT, lw=1.1)
    ax.text(x, -0.8, lab, ha="center", va="top", fontsize=8.3, color=C_TXT)

ax.text(0.15, -2.4,
        f"k = days from discharge to first dispensing (0–30; median {d2t['glp_median']} [IQR {d2t['glp_q1']}–{d2t['glp_q3']}] days "
        f"for GLP-1RA and {d2t['sglt_median']} [{d2t['sglt_q1']}–{d2t['sglt_q3']}] for SGLT2i). Not to scale.\n"
        "*Inpatient stays starting ≤1 day after the previous discharge (transfers, continuation stays) were merged into the index episode.\n"
        "†Hospitalizations starting within 7 days after the end of the index episode were not counted as outcome events.",
        ha="left", va="bottom", fontsize=7.6, color="#555555", style="italic")
plt.tight_layout(pad=0.3)
for ext in ("png", "pdf", "svg"):
    fig.savefig(OUT / f"Figure1.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
print("Saved Figure 1")
