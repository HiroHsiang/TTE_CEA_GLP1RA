"""HER revision -- Figure 2: cohort flow for the revised emulation (time zero = first dispensing).

Upstream counts: analysis/07_t1_glp1ra_vs_sglt2i/input/export_t1_current_flow_counts.csv
Time-zero exclusions and arms: analysis/08_her_revision/outputs/tables/clin_primary_flow.csv
Output: analysis/08_her_revision/outputs/figures/Figure2.{png,pdf,svg}
Run from the worktree root: python analysis/08_her_revision/py/fig2_flow.py
"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT = Path(__file__).resolve().parents[3]
UP = ROOT / "analysis/07_t1_glp1ra_vs_sglt2i/input/export_t1_current_flow_counts.csv"
FLOW = ROOT / "analysis/08_her_revision/outputs/tables/clin_primary_flow.csv"
OUT = ROOT / "analysis/08_her_revision/outputs/figures"
OUT.mkdir(parents=True, exist_ok=True)

up = {r["node_label"]: int(r["n"]) for r in csv.DictReader(open(UP, encoding="utf-8"))}
fl = {r["step"]: (int(r["glp1ra"]), int(r["sglt2i"])) for r in csv.DictReader(open(FLOW, encoding="utf-8"))}
n_init = sum(fl["start"])
excl_t0 = {k: fl[k] for k in ("excl_same_day_dual", "excl_event_on_or_before_t0", "excl_not_at_risk")}
n_excl_t0 = sum(sum(v) for v in excl_t0.values())
glp, sglt = fl["final"]
assert n_init == up["Final emulated trial cohort"] and n_init - n_excl_t0 == glp + sglt
f = lambda n: f"{n:,}"

C_MAIN, C_EXCL, C_SPLIT = "#1a5276", "#922b21", "#1e8449"
BG_MAIN, BG_EXCL, BG_SPLIT = "#d6eaf8", "#fadbd8", "#d5f5e3"
C_ARROW, C_TEXT = "#2c3e50", "#2c3e50"

fig, ax = plt.subplots(figsize=(10, 10.2))
ax.set_xlim(0, 10)
ax.set_ylim(1.2, 12.9)
ax.axis("off")


def box(cx, cy, w, h, title, body, fc, ec, fs=9.5):
    ax.add_patch(FancyBboxPatch((cx - w / 2, cy - h / 2), w, h, boxstyle="round,pad=0.08",
                                linewidth=1.4, facecolor=fc, edgecolor=ec, zorder=3))
    if title:
        n_body = len(body.split("\n")) if body else 0
        ax.text(cx, cy + 0.11 * n_body, title, ha="center", va="center", fontsize=fs,
                fontweight="bold", color=ec, zorder=4)
        if body:
            ax.text(cx, cy - 0.13 * max(n_body, 1) - 0.02, body, ha="center", va="center",
                    fontsize=fs - 0.7, color=C_TEXT, zorder=4, linespacing=1.35)
    else:
        ax.text(cx, cy, body, ha="center", va="center", fontsize=fs, color=C_TEXT, zorder=4, linespacing=1.35)


def vline(x, y1, y2, arrow=True):
    if arrow:
        ax.annotate("", xy=(x, y2), xytext=(x, y1),
                    arrowprops=dict(arrowstyle="-|>", color=C_ARROW, lw=1.3, mutation_scale=14), zorder=2)
    else:
        ax.plot([x, x], [y1, y2], color=C_ARROW, lw=1.3, zorder=2)


def branch(y, x_from, box_cx, box_w):
    ax.annotate("", xy=(box_cx - box_w / 2, y), xytext=(x_from, y),
                arrowprops=dict(arrowstyle="-|>", color=C_ARROW, lw=1.3, mutation_scale=12), zorder=2)


LX, RX, BW, BH, EW = 3.3, 7.75, 4.4, 0.85, 3.9
Y = [12.2, 10.3, 6.7, 4.35]
box(LX, Y[0], BW, BH, "Patients hospitalized for acute ischemic stroke", f"N = {f(up['AIS candidate patients within study window'])}", BG_MAIN, C_MAIN)
box(LX, Y[1], BW, BH, "Acute ischemic stroke with type 2 diabetes", f"N = {f(up['AIS + T2DM candidate patients'])}", BG_MAIN, C_MAIN)
box(LX, Y[2], BW, 1.05, "New users initiating GLP-1RA or SGLT2i\nwithin 30 days after discharge",
    f"N = {f(n_init)} (first class GLP-1RA {f(fl['start'][0])}; SGLT2i {f(fl['start'][1])})", BG_MAIN, C_MAIN, fs=9.2)
box(LX, Y[3], BW, BH, "Eligible at time zero (first dispensing)", f"N = {f(glp + sglt)}", BG_MAIN, C_MAIN)
box(LX - 1.2, 2.55, 2.1, BH, "GLP-1RA", f"n = {f(glp)}", BG_SPLIT, C_SPLIT)
box(LX + 1.2, 2.55, 2.1, BH, "SGLT2i", f"n = {f(sglt)}", BG_SPLIT, C_SPLIT)

excl = [
    (11.25, 0.62, f"No type 2 diabetes evidence\nn = {f(up['Excluded: no T2DM evidence'])}"),
    (9.5, 0.62, f"Insufficient baseline observability\nn = {f(up['Excluded: insufficient baseline observability'])}"),
    (8.62, 0.62, f"Prior GLP-1RA or SGLT2i use (not new users)\nn = {f(up['Excluded: not new users during baseline washout'])}"),
    (7.74, 0.62, f"No GLP-1RA or SGLT2i within 30 days after discharge\nn = {f(up['Excluded: no GLP-1RA/SGLT2i initiation within 30 days'])}"),
    (5.45, 1.42, "Not eligible at time zero, n = {}\n"
                 "Both classes dispensed on the same day: {}\n"
                 "Outcome event on or before time zero: {}\n"
                 "   (GLP-1RA {}; SGLT2i {})\n"
                 "Not at risk after the clean period: {}".format(
                     f(n_excl_t0), f(sum(excl_t0["excl_same_day_dual"])), f(sum(excl_t0["excl_event_on_or_before_t0"])),
                     excl_t0["excl_event_on_or_before_t0"][0], excl_t0["excl_event_on_or_before_t0"][1],
                     f(sum(excl_t0["excl_not_at_risk"])))),
]
for yy, hh, txt in excl:
    box(RX, yy, EW, hh, None, txt, BG_EXCL, C_EXCL, fs=8.6)

vline(LX, Y[0] - BH / 2, Y[1] + BH / 2)
vline(LX, Y[1] - BH / 2, Y[2] + 1.05 / 2)
vline(LX, Y[2] - 1.05 / 2, Y[3] + BH / 2)
for yy in (11.25,):
    branch(yy, LX, RX, EW)
for yy in (9.5, 8.62, 7.74):
    branch(yy, LX, RX, EW)
branch(5.45, LX, RX, EW)
fy = Y[3] - BH / 2
vline(LX, fy, fy - 0.45, arrow=False)
ax.plot([LX - 1.2, LX + 1.2], [fy - 0.45, fy - 0.45], color=C_ARROW, lw=1.3, zorder=2)
vline(LX - 1.2, fy - 0.45, 2.55 + BH / 2)
vline(LX + 1.2, fy - 0.45, 2.55 + BH / 2)

ax.text(0.25, 1.35,
        "Time zero = date of the first GLP-1RA or SGLT2i dispensing within 30 days after discharge; arms are defined by the first\n"
        "dispensed class, and later add-on or switching did not change assignment (treatment policy). Outcomes are counted after a\n"
        "7-day clean period following the index episode (contiguous inpatient stays merged).",
        ha="left", va="bottom", fontsize=7.8, color="#555555", style="italic")
plt.tight_layout(pad=0.3)
for ext in ("png", "pdf", "svg"):
    fig.savefig(OUT / f"Figure2.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
print("Saved Figure 2")
