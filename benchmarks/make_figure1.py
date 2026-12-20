"""
Results figure: where the abasic site actually lands.

  (A) admissible abasic-site positions by probe length, with the positions
      PrimerLab chose for every probe it designed
  (B) abasic-site position implied by the first site PrimedRPA's acceptance
      rule finds, for each distinct probe it returned (all 48 nt)

The two panels share the y axis, so the admissible band reads straight across.
The probe layout and the spatial rules themselves belong to the architecture
figure, so they are not repeated here.

Everything plotted is read from benchmark outputs; nothing is typed in.

Usage:
    python benchmarks/make_figure1.py \\
        --primedrpa-outputs <dir with *_Output_Sets.csv> --out-dir <dir>
"""

from __future__ import annotations

import argparse
import csv
import random
import sys
from collections import Counter
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle

BENCH_DIR = Path(__file__).resolve().parent
RESULTS_DIR = BENCH_DIR / "results"
sys.path.insert(0, str(BENCH_DIR))
from compare_primedrpa import primedrpa_first_label_site  # noqa: E402

THF_MIN, MIN_DOWNSTREAM = 30, 15

# Palette validated with the dataviz skill's validator (light surface):
# CVD dE 24.7, normal-vision dE 33.6, both >= 3:1 contrast.
PRIMERLAB = "#2a78d6"
PRIMEDRPA = "#eb6834"
INK = "#0b0b0b"
INK_2 = "#52514e"
GRID = "#d9d8d4"
BAND = "#e4e3df"   # admissible window: neutral, not a categorical colour


def use_times_new_roman() -> None:
    for path in ("/mnt/c/Windows/Fonts/times.ttf", "/mnt/c/Windows/Fonts/timesbd.ttf",
                 "/mnt/c/Windows/Fonts/timesi.ttf"):
        if Path(path).exists():
            font_manager.fontManager.addfont(path)
    plt.rcParams.update({
        "font.family": "Times New Roman", "font.size": 8,
        "axes.titlesize": 8, "axes.labelsize": 8,
        "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
        "axes.edgecolor": INK_2, "axes.linewidth": 0.6,
        "xtick.color": INK_2, "ytick.color": INK_2,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "text.color": INK, "axes.labelcolor": INK,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def primerlab_positions() -> list:
    points = []
    for name in ("raa_probes.csv", "raa_probes_expanded.csv"):
        with (RESULTS_DIR / name).open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                if row["probe_designed"] == "True":
                    points.append((int(row["probe_length_nt"]),
                                   int(row["thf_index_5prime"])))
    return points


def primedrpa_positions(directory: Path) -> tuple:
    probes = set()
    for path in sorted(directory.glob("*_Output_Sets.csv")):
        with path.open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                probes.add(row["Probe (P)"].strip().upper())
    lengths = Counter(len(p) for p in probes)
    positions, unlabelled = [], 0
    for probe in probes:
        site = primedrpa_first_label_site(probe)
        if site is None:
            unlabelled += 1
            continue
        positions.append((site[0] + site[1]) // 2)
    return positions, len(probes), lengths, unlabelled


def panel_a(ax) -> None:
    length, t, f, q = 48, 31, 29, 33
    ax.set_xlim(-3.5, 56)
    ax.set_ylim(-2.75, 2.45)
    ax.axis("off")

    ax.add_patch(Rectangle((THF_MIN - 0.5, -0.55), (length - MIN_DOWNSTREAM - 1) - THF_MIN + 1,
                           1.1, facecolor=BAND, edgecolor="none", zorder=0))
    ax.plot([0, length], [0, 0], color=INK, lw=2.2, solid_capstyle="butt", zorder=1)
    ax.text(-0.8, 0, "5′", ha="right", va="center", fontsize=8.5)
    ax.text(length + 0.6, 0, "3′ C3 block", ha="left", va="center", fontsize=8)

    ax.plot(f, 0, "o", ms=6.5, mfc="white", mec=INK, mew=1.1, zorder=3)
    ax.plot(t, 0, "s", ms=6.5, mfc=INK, mec=INK, zorder=3)
    ax.plot(q, 0, "D", ms=6, mfc="white", mec=INK, mew=1.1, zorder=3)
    ax.annotate("Fluorophore (dT)", (f, 0.35), (f - 7, 1.55), ha="center", fontsize=7.5,
                arrowprops=dict(arrowstyle="-", lw=0.6, color=INK_2))
    ax.annotate("THF abasic site", (t, 0.35), (t, 1.95), ha="center", fontsize=7.5,
                arrowprops=dict(arrowstyle="-", lw=0.6, color=INK_2))
    ax.annotate("Quencher (dT)", (q, 0.35), (q + 7.5, 1.55), ha="center", fontsize=7.5,
                arrowprops=dict(arrowstyle="-", lw=0.6, color=INK_2))

    def bracket(x0, x1, y, label):
        ax.annotate("", (x0, y), (x1, y),
                    arrowprops=dict(arrowstyle="<->", lw=0.7, color=INK_2,
                                    shrinkA=0, shrinkB=0))
        ax.text((x0 + x1) / 2, y - 0.3, label, ha="center", va="top", fontsize=7.5)

    bracket(0, t, -1.75, "≥ 30 nt upstream: cleaved fragment must still prime")
    bracket(t + 1, length, -1.75, "≥ 15 nt downstream")
    ax.text(THF_MIN + 1, -0.68, "admissible 30–32", ha="center", va="top",
            fontsize=6.5, color=INK_2)
    ax.text(length / 2, 2.35, "48 nt probe: labels ≤ 3 positions either side of the abasic site",
            ha="center", va="bottom", fontsize=7.5, color=INK_2)
    ax.set_title("A", loc="left", fontweight="bold", fontsize=9, pad=2)


def panel_b(ax, points: list) -> None:
    rng = random.Random(20260101)
    for length in range(46, 53):
        low, high = THF_MIN, length - MIN_DOWNSTREAM - 1
        ax.add_patch(Rectangle((length - 0.38, low - 0.5), 0.76, high - low + 1,
                               facecolor=BAND, edgecolor="none", zorder=0))
    xs = [L + rng.uniform(-0.3, 0.3) for L, _ in points]
    ys = [t + rng.uniform(-0.28, 0.28) for _, t in points]
    ax.scatter(xs, ys, s=9, color=PRIMERLAB, edgecolors="white", linewidths=0.35, zorder=2)
    ax.set_xticks(range(46, 53))
    ax.set_xlim(45.4, 52.6)
    ax.set_xlabel("Probe length (nt)")
    ax.set_ylabel("Abasic-site position (nt from 5′ end)")
    ax.text(45.6, 37.0, f"PrimerLab, {len(points)} probes", ha="left", va="center",
            fontsize=7.5, color=INK)
    ax.text(52.5, 27.4, "shaded: admissible, 30 ≤ t ≤ L − 16", ha="right", va="center",
            fontsize=7, color=INK_2)
    ax.set_title("A", loc="left", fontweight="bold", fontsize=9, pad=2)


def panel_c(ax, positions: list, n_probes: int) -> None:
    counts = Counter(positions)
    ax.add_patch(Rectangle((0, THF_MIN - 0.5), 1, 3, transform=ax.get_yaxis_transform(),
                           facecolor=BAND, edgecolor="none", zorder=0))
    ys = sorted(counts)
    ax.barh(ys, [counts[y] for y in ys], height=0.72, color=PRIMEDRPA,
            edgecolor="white", linewidth=0.5, zorder=2)
    inside = sum(c for y, c in counts.items() if THF_MIN <= y <= 32)
    ax.set_xlabel("Distinct probes")
    ax.tick_params(axis="y", labelleft=False)
    ax.text(0.97, 0.96, f"PrimedRPA, {n_probes} probes (48 nt)\nfirst acceptable site",
            transform=ax.transAxes, ha="right", va="top", fontsize=7.5, color=INK)
    ax.text(0.97, 0.80, f"{inside} ({100 * inside / n_probes:.1f}%) inside 30–32",
            transform=ax.transAxes, ha="right", va="top", fontsize=7.5, color=INK)
    ax.set_title("B", loc="left", fontweight="bold", fontsize=9, pad=2)
    return inside


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--primedrpa-outputs", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--name", default="figure_2")
    args = parser.parse_args()

    use_times_new_roman()
    points = primerlab_positions()
    positions, n_probes, lengths, unlabelled = primedrpa_positions(args.primedrpa_outputs)
    if set(lengths) != {48}:
        raise SystemExit(f"panel C assumes 48 nt probes; found lengths {dict(lengths)}")

    fig = plt.figure(figsize=(17.4 / 2.54, 8.0 / 2.54))
    grid = fig.add_gridspec(1, 2, width_ratios=[1.55, 1], wspace=0.06,
                            left=0.085, right=0.985, top=0.94, bottom=0.135)
    ax_b = fig.add_subplot(grid[0, 0])
    ax_c = fig.add_subplot(grid[0, 1], sharey=ax_b)
    panel_b(ax_b, points)
    inside = panel_c(ax_c, positions, n_probes)

    all_y = [t for _, t in points] + positions
    ax_b.set_ylim(min(all_y) - 1.2, max(all_y) + 1.6)
    for ax in (ax_b, ax_c):
        ax.grid(axis="y", color=GRID, lw=0.5, zorder=-1)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    for ext, dpi in (("png", 600), ("pdf", None)):
        fig.savefig(args.out_dir / f"{args.name}.{ext}", dpi=dpi)
    print(f"PrimerLab points: {len(points)}, outside window: "
          f"{sum(1 for L, t in points if not THF_MIN <= t <= L - MIN_DOWNSTREAM - 1)}")
    print(f"PrimedRPA probes: {n_probes}, inside 30-32: {inside}, no label site: {unlabelled}")
    print(f"wrote {args.name}.png / {args.name}.pdf to {args.out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
