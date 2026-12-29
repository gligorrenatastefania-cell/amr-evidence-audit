"""The figure for the project: what correcting the extraction faults did.

Two panels, each with its own axis, because the two quantities are different
measures. Values are taken from results/noise.txt and results/censored_models.txt
for "after", and from docs/RETRACTED.md for "before".
"""

import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = pathlib.Path(__file__).resolve().parents[1]
BEFORE, AFTER = "#f47230", "#257de0"
INK, INK_SOFT, SURFACE = "#191919", "#666666", "#ffffff"

# Panel A: median disagreement between two papers about the same variant, in the
# same host, for the same drug (log2 dilutions).
DISAGREEMENT = [("Meropenem", 6.5, 0.0), ("Ceftazidime-avibactam", 7.1, 1.5),
                ("Cefiderocol", 6.5, 1.8)]
# Panel B: how much the sequence-based model beats a constant baseline
# (log2 dilutions; above zero the model is better).
GAIN = [("Meropenem", -0.33, 1.15), ("Ceftazidime", 1.10, -0.28),
        ("Ceftazidime-avibactam", 0.36, -0.01)]


def panel(ax, rows, title, subtitle, zero_line=False):
    ax.set_facecolor(SURFACE)
    labels = [r[0] for r in rows]
    y = list(range(len(rows)))[::-1]
    for (name, before, after), yy in zip(rows, y):
        ax.annotate("", xy=(after, yy), xytext=(before, yy),
                    arrowprops=dict(arrowstyle="-|>", color=INK_SOFT,
                                    linewidth=1.2, shrinkA=7, shrinkB=9,
                                    alpha=0.55))
        ax.plot([before], [yy], "o", markersize=9, color=BEFORE, zorder=3,
                markeredgecolor=SURFACE, markeredgewidth=2)
        ax.plot([after], [yy], "o", markersize=9, color=AFTER, zorder=3,
                markeredgecolor=SURFACE, markeredgewidth=2)
        for value, colour in ((before, BEFORE), (after, AFTER)):
            ax.annotate(f"{value:+.2f}" if zero_line else f"{value:.1f}",
                        (value, yy), textcoords="offset points",
                        xytext=(0, 13), ha="center", fontsize=9, color=INK)
    if zero_line:
        ax.axvline(0, color=INK_SOFT, linewidth=1, alpha=0.5, zorder=1)
        ax.annotate("model no better\nthan a constant", (0, -0.20),
                    ha="center", va="top", fontsize=8.5, color=INK_SOFT)
    ax.set_yticks(y, labels, fontsize=10, color=INK)
    ax.set_ylim(-0.95, len(rows) - 0.35)
    ax.set_title(title, fontsize=12.5, color=INK, loc="left", pad=20)
    ax.annotate(subtitle, (0, 1.02), xycoords="axes fraction", fontsize=9.5,
                color=INK_SOFT, va="bottom")
    ax.grid(axis="x", color="#e6e6e6", linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#d9d9d9")
    ax.tick_params(axis="x", colors=INK_SOFT, labelsize=9, length=0)
    ax.tick_params(axis="y", length=0)


def main() -> None:
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(12.4, 5.3), facecolor=SURFACE,
        gridspec_kw={"wspace": 0.46, "width_ratios": [1, 1.05]})
    fig.subplots_adjust(top=0.70, bottom=0.17, left=0.145, right=0.97)

    panel(left, DISAGREEMENT,
          "How much two papers disagree",
          "about the same variant, in the same host (log\u2082 dilutions)")
    left.set_xlim(-0.6, 8.2)

    panel(right, GAIN,
          "Whether the sequence predicts the MIC",
          "model advantage over a constant baseline (log\u2082 dilutions)",
          zero_line=True)
    right.set_xlim(-1.1, 1.9)

    handles = [plt.Line2D([], [], marker="o", linestyle="", markersize=9,
                          color=BEFORE, label="as first reported"),
               plt.Line2D([], [], marker="o", linestyle="", markersize=9,
                          color=AFTER, label="after correcting nine extraction faults")]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False,
               fontsize=10, labelcolor=INK, bbox_to_anchor=(0.5, 0.005))
    fig.text(0.072, 0.945, "Nine faults in reading tables, and what correcting them did",
             fontsize=16, color=INK, ha="left", fontweight="bold")
    fig.text(0.072, 0.885,
             "KPC \u03b2-lactamase corpus: 3,685 MIC values, 115 variants, 96 open-access papers",
             fontsize=10.5, color=INK_SOFT, ha="left")

    out = ROOT / "figures" / "conclusion-reversals.png"
    fig.savefig(out, dpi=200, facecolor=SURFACE)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
