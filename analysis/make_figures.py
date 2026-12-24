"""Figures of the repository, all produced from files in this repository (no network, no hidden numbers).

  python3 -m analysis.make_figures            # writes figures/*.png

Figure 1  D against its refit null on synthetic data, rate-matched groups (ledger C-118, C-119, C-123, C-127)
Figure 2  growth of the evidence ledger by round (ledger/*.yaml)
Figure 3  the QT45 74-nt reference and the triplet frames used by the read-level statistics (C-62, C-77, C-106)
Figure 4  the exact Eigen threshold for a 45-nt template (analysis/eigen_threshold.py)
Also: social_preview.png (1280 x 640, for GitHub Settings > Social preview; upload by hand)

Style: one validated light palette (blue, orange; `validate_palette` run on white), text in neutral inks, thin marks,
direct labels. Colours carry identity only together with a label or a marker shape.
"""
import csv
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from analysis import eigen_threshold as ET  # noqa: E402

BLUE, ORANGE = "#257de0", "#f47230"
INK, INK2, GRID, SURFACE = "#191919", "#666666", "#e6e6e6", "#ffffff"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": "#b0b0b0", "axes.linewidth": 0.8,
    "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
    "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "savefig.facecolor": SURFACE,
})


def _save(fig, name, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    path = out / name
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return path


def _jsonl(path):
    return [json.loads(x) for x in Path(path).read_text(encoding="utf-8").splitlines() if x.strip()]


def _design_rows(name):
    rows = list(csv.DictReader((ROOT / f"analysis/results/matched_design_{name}_N50k_B250.csv").open(encoding="utf-8")))
    return [(float(x["D"]) / float(x["null_mean"]), float(x["D"]) > float(x["null_p975"])) for x in rows]


def _panel(ax, groups, ylim, rng, title):
    ax.axhline(1.0, color="#9a9a9a", lw=1.0, ls=(0, (4, 3)), zorder=1)
    for i, (label, col, pts) in enumerate(groups):
        y = np.array([p[0] for p in pts])
        above = np.array([p[1] for p in pts])
        x = i + (rng.uniform(-0.16, 0.16, len(y)) if len(y) > 1 else np.zeros(1))
        ax.scatter(x[~above], y[~above], s=40, facecolor=SURFACE, edgecolor=col, linewidth=1.6, zorder=3)
        ax.scatter(x[above], y[above], s=50, facecolor=col, edgecolor=SURFACE, linewidth=1.2, zorder=4)
        ax.text(i, ylim[1] - 0.012, f"{int(above.sum())} of {len(y)}", ha="center", va="top", fontsize=8.5, color=INK, fontweight="bold")
    ax.set_xlim(-0.55, len(groups) - 0.45)
    ax.set_ylim(*ylim)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([g[0] for g in groups], fontsize=7.6, color=INK)
    ax.yaxis.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(axis="x", length=0)
    ax.set_title(title, loc="left", fontsize=8.6, color=INK, fontweight="bold")


def fig1_d_against_null(out):
    r500 = _jsonl(ROOT / "rounds/raw/round21_gpt_scale_run/round21_independent_runs_keyed.jsonl")
    p500 = json.loads((ROOT / "rounds/raw/round21_gpt_scale_run/round21_parity_N500k_B1000.json").read_text(encoding="utf-8"))
    left = [
        ("Independent\nrate 0.02", BLUE, _design_rows("independent_0.02")),
        ("Parity matched\nto 0.02", ORANGE, _design_rows("parity_matched_0.02")),
        ("Independent\nrate 0.05", BLUE, _design_rows("independent_0.05")),
        ("Parity matched\nto 0.05", ORANGE, _design_rows("parity_matched_0.05")),
        ("Parity original\n(rate 0.0775)", ORANGE, _design_rows("parity_original")),
    ]
    right = [(f"Independent\nrate {r:g}", BLUE, [(x["ratio"], x["D"] > x["p975"]) for x in r500 if x["rate"] == r]) for r in (0.005, 0.02, 0.05)]
    right.append(("Parity original\n(one matrix)", ORANGE, [(p500["ratio"], p500["D"] > p500["null_p975"])]))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.4, 4.4), sharey=True, gridspec_kw={"width_ratios": [5, 4]})
    rng = np.random.default_rng(7)
    ylim = (0.78, 1.42)
    _panel(a1, left, ylim, rng, "50,000 reads, B 250 (Claude): error rates matched")
    _panel(a2, right, ylim, rng, "500,000 reads, B 1000 (GPT's program)")
    a1.set_ylabel("D / mean of its refit null")
    a2.tick_params(axis="y", length=0)
    a1.scatter([], [], s=40, facecolor=SURFACE, edgecolor=INK2, linewidth=1.6, label="D inside its null")
    a1.scatter([], [], s=50, facecolor=INK2, edgecolor=SURFACE, linewidth=1.2, label="D above its null 97.5th percentile (count on top)")
    a1.legend(loc="lower right", frameon=False, fontsize=7.4, labelcolor=INK2, handletextpad=0.3, borderaxespad=0.2)
    fig.suptitle("Synthetic data only: D against its refit null", x=0.065, y=0.985, ha="left", fontsize=11, fontweight="bold", color=INK)
    fig.text(0.065, 0.915, "One dot per simulated data set. Parity exceeds independent errors only at the higher error rate and overlaps them at 0.02;\n"
             "the parity generator's own marginal rate is 0.0775, so only the matched groups are comparable. No margin is set (C-123, C-125, C-127).",
             fontsize=7.8, color=INK2, va="top")
    fig.subplots_adjust(left=0.08, right=0.985, top=0.78, bottom=0.15, wspace=0.05)
    return _save(fig, "fig1_d_against_null.png", out)


def fig2_ledger_growth(out):
    claims = yaml.safe_load((ROOT / "ledger/claims.yaml").read_text(encoding="utf-8"))["claims"]
    corr = yaml.safe_load((ROOT / "ledger/corrections.yaml").read_text(encoding="utf-8"))["corrections"]
    last = max(max(c["round"] for c in claims), max(c["round"] for c in corr))
    rounds = np.arange(1, last + 1)
    cum = lambda items: np.array([sum(1 for i in items if i["round"] <= r) for r in rounds])
    cc, cx = cum(claims), cum(corr)
    fig, ax = plt.subplots(figsize=(7.4, 3.9))
    ax.plot(rounds, cc, color=BLUE, lw=2.0, solid_capstyle="round", zorder=3)
    ax.plot(rounds, cx, color=ORANGE, lw=2.0, solid_capstyle="round", zorder=3)
    ax.scatter(rounds[-1:], cc[-1:], s=40, color=BLUE, edgecolor=SURFACE, linewidth=1.2, zorder=4)
    ax.scatter(rounds[-1:], cx[-1:], s=40, color=ORANGE, edgecolor=SURFACE, linewidth=1.2, zorder=4)
    ax.text(rounds[-1] + 0.35, cc[-1], f"Claims  {cc[-1]}", va="center", fontsize=9, color=INK, fontweight="bold")
    ax.text(rounds[-1] + 0.35, cx[-1], f"Corrections  {cx[-1]}", va="center", fontsize=9, color=INK, fontweight="bold")
    ax.set_xlim(1, last + 5.5)
    ax.set_ylim(0, cc[-1] * 1.08)
    ax.set_xticks(range(1, last + 1, 3) if last > 12 else rounds)
    ax.set_xlabel("round")
    ax.set_ylabel("entries in the ledger (cumulative)")
    ax.yaxis.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    fig.suptitle("Corrections are logged, not erased", x=0.075, y=0.985, ha="left", fontsize=11, fontweight="bold", color=INK)
    fig.text(0.075, 0.915, "Claims and corrections in the ledger, by the round recorded on each entry. Every correction names who made the earlier error.",
             fontsize=8, color=INK2, va="top")
    fig.subplots_adjust(left=0.09, right=0.98, top=0.82, bottom=0.14)
    return _save(fig, "fig2_ledger_growth.png", out)


def _cells(ax, y, h, x0, n_cells, width, facecolor, labels=None, fontsize=7):
    for k in range(n_cells):
        ax.add_patch(plt.Rectangle((x0 + k * width + 0.12, y), width - 0.24, h, facecolor=facecolor, edgecolor="none"))
        if labels:
            ax.text(x0 + k * width + width / 2, y + h / 2, labels[k], ha="center", va="center", fontsize=fontsize, color="#ffffff", fontweight="bold")


def fig3_qt45_windows(out):
    left, window, right = 16, 45, 13
    fig, ax = plt.subplots(figsize=(7.6, 3.6))
    ax.set_xlim(-26, 75)
    ax.set_ylim(-0.4, 7.2)
    ax.axis("off")
    h = 0.9
    # reference
    ax.text(-0.5, 6.55, "Reference, 74 nt", ha="right", va="center", fontsize=8.5, color=INK)
    ax.add_patch(plt.Rectangle((0, 6.1), left, h, facecolor="#b8b8b8", edgecolor="none"))
    ax.add_patch(plt.Rectangle((left + 0.12, 6.1), window - 0.24, h, facecolor="#cfe1f7", edgecolor="none"))
    ax.add_patch(plt.Rectangle((left + window, 6.1), right, h, facecolor="#b8b8b8", edgecolor="none"))
    ax.text(left / 2, 6.55, "left primer\n16 nt", ha="center", va="center", fontsize=7.2, color=INK)
    ax.text(left + window / 2, 6.55, "analysis window, 45 nt", ha="center", va="center", fontsize=8, color=INK)
    ax.text(left + window + right / 2, 6.55, "right primer\n13 nt", ha="center", va="center", fontsize=7.2, color=INK)
    # window position ticks
    for pos, lab in ((left, "nt 17"), (left + window, "nt 61")):
        ax.plot([pos, pos], [5.95, 5.35], color="#9a9a9a", lw=0.8)
    ax.plot([left, left + window], [5.35, 5.35], color="#9a9a9a", lw=0.8)
    # plus strand frame
    x0 = left
    ax.text(-0.5, 4.1, "(+) strand\n13 triplets + hexamer", ha="right", va="center", fontsize=8.5, color=INK)
    _cells(ax, 3.65, h, x0, 7, 3, BLUE, [f"{k}" for k in range(1, 8)])
    ax.add_patch(plt.Rectangle((x0 + 21 + 0.12, 3.65), 6 - 0.24, h, facecolor=ORANGE, edgecolor="none"))
    ax.text(x0 + 24, 4.1, "hexamer", ha="center", va="center", fontsize=6.2, color="#ffffff", fontweight="bold")
    _cells(ax, 3.65, h, x0 + 27, 6, 3, BLUE, [f"{k}" for k in range(8, 14)])
    ax.text(x0 + 24, 3.2, "kept out of the triplet\nstatistics (v0.5, C-106)", ha="center", va="top", fontsize=7.2, color=INK2)
    # minus strand frame
    ax.text(-0.5, 1.45, "(\u2212) strand\n15 triplets", ha="right", va="center", fontsize=8.5, color=INK)
    _cells(ax, 1.0, h, x0, 15, 3, BLUE, [f"{k}" for k in range(1, 16)])
    # scale
    ax.plot([left, left + 10], [0.1, 0.1], color=INK2, lw=1.0)
    ax.text(left + 5, -0.05, "10 nt", ha="center", va="top", fontsize=7.2, color=INK2)
    fig.suptitle("The QT45 window and the frames of the triplet statistics", x=0.04, y=0.985, ha="left", fontsize=11, fontweight="bold", color=INK)
    fig.text(0.04, 0.915, "To scale, from the reference files of the Zenodo archive (C-62, C-77). Blue cells: triplets, numbered from the 5' end.",
             fontsize=8, color=INK2, va="top")
    fig.subplots_adjust(left=0.02, right=0.99, top=0.8, bottom=0.02)
    return _save(fig, "fig3_qt45_windows.png", out)


def fig4_eigen(out):
    L = 45
    q = np.linspace(0.90, 0.995, 200)
    s = np.array([ET.sigma_min_independent(x, L) for x in q])
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    ax.plot(q * 100, s, color=BLUE, lw=2.0, solid_capstyle="round", zorder=3)
    q0 = 0.941
    s0 = ET.sigma_min_independent(q0, L)
    ax.scatter([q0 * 100], [s0], s=48, color=BLUE, edgecolor=SURFACE, linewidth=1.2, zorder=4)
    ax.annotate(f"94.1 % per nt:  \u03c3_min = {s0:.2f}", (q0 * 100, s0), xytext=(95.1, 28), fontsize=8.5, color=INK, fontweight="bold",
                arrowprops=dict(arrowstyle="-", color="#9a9a9a", lw=0.8))
    for frac, name in ((0.109, "(\u2212) step, 10.9 % perfect copies"), (0.434, "(+) step, 43.4 % perfect copies")):
        v = 1 / frac
        ax.axhline(v, color="#9a9a9a", lw=1.0, ls=(0, (4, 3)), zorder=1)
        ax.text(90.15, v * 1.04, f"1/Q = {v:.2f}   {name}", ha="left", va="bottom", fontsize=8, color=INK2)
    ax.set_yscale("log")
    ax.set_ylim(1, 150)
    ax.set_xlim(90, 99.6)
    ax.set_yticks([1, 2, 5, 10, 20, 50, 100])
    ax.set_yticklabels(["1", "2", "5", "10", "20", "50", "100"])
    ax.set_xlabel("per-nucleotide fidelity q (%)")
    ax.set_ylabel("minimum selective advantage \u03c3_min = q^(\u2212L)")
    ax.yaxis.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    fig.suptitle("Exact Eigen threshold for a 45-nt template", x=0.08, y=0.985, ha="left", fontsize=11, fontweight="bold", color=INK)
    fig.text(0.08, 0.915, "Independent errors, single-peak model (a model, not an observation). Dashed lines: 1/Q from the two measured\n"
             "perfect-copy fractions; whether a complete cycle crosses the threshold cannot be decided with current data.", fontsize=8, color=INK2, va="top")
    fig.subplots_adjust(left=0.1, right=0.98, top=0.79, bottom=0.13)
    return _save(fig, "fig4_eigen_threshold.png", out)


def social_preview(out):
    """1280 x 640 card for the repository's social preview (GitHub: Settings, Social preview; upload by hand)."""
    fig = plt.figure(figsize=(6.4, 3.2))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 64)
    ax.set_ylim(0, 32)
    ax.axis("off")
    ax.text(4, 23.0, "chemistry-to-life", fontsize=27, fontweight="bold", color=INK, va="center")
    ax.text(4, 17.6, "Evidence ledger and tested calculations:", fontsize=11.5, color=INK, va="center")
    ax.text(4, 14.6, "from the origin of life to cooperation", fontsize=11.5, color=INK, va="center")
    # the (+) strand frame of the paper's ribozyme, to scale: 7 triplets, a hexamer, 6 triplets (see figure 3)
    x0, h, y, cell = 4, 2.1, 7.6, 2.0
    for k in range(7):
        ax.add_patch(plt.Rectangle((x0 + k * cell, y), cell - 0.3, h, facecolor=BLUE, edgecolor="none"))
    ax.add_patch(plt.Rectangle((x0 + 7 * cell, y), 2 * cell - 0.3, h, facecolor=ORANGE, edgecolor="none"))
    for k in range(6):
        ax.add_patch(plt.Rectangle((x0 + (9 + k) * cell, y), cell - 0.3, h, facecolor=BLUE, edgecolor="none"))
    ax.text(4, 4.6, "Not peer reviewed. Agreement between two AI analysts is not verification.", fontsize=7.6, color=INK2, va="center")
    ax.text(4, 2.4, "github.com/aminshahsaheb/chemistry-to-life", fontsize=7.6, color=INK2, va="center")
    return _save(fig, "social_preview.png", out)


def main(out=ROOT / "figures"):
    return [f(out) for f in (fig1_d_against_null, fig2_ledger_growth, fig3_qt45_windows, fig4_eigen)]


if __name__ == "__main__":
    for p in main() + [social_preview(ROOT / "figures")]:
        print("wrote", p.relative_to(ROOT))
