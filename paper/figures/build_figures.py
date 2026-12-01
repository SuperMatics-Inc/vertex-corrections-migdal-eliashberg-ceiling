"""Build the manuscript figures from the strip argument and the pinned R7 log."""

import os
import re
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
R7_LOG = HERE.parents[1] / "records/R7-flat-sheet-certificate/cert_default.log"
BLUE, AMBER, INK = "#0072B2", "#B34D00", "#222222"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "pdf.fonttype": 42})


def save(fig, stem):
    stamp = datetime.fromtimestamp(int(os.environ["SOURCE_DATE_EPOCH"]), timezone.utc)
    fig.savefig(HERE / f"{stem}.pdf", metadata={"CreationDate": stamp})
    fig.savefig(HERE / f"{stem}.png", dpi=170)
    plt.close(fig)


def geometry():
    fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.3))
    fig.subplots_adjust(left=0.04, right=0.96, bottom=0.16, top=0.82, wspace=0.34)
    for ax in axes:
        ax.set(xlim=(-1.05, 1.05), ylim=(-0.7, 0.7), aspect="equal")
        ax.axis("off")
    left, right = axes
    left.set_title("Locally parallel strips", fontweight="bold", pad=9)
    left.add_patch(Rectangle((-0.89, -0.16), 1.78, 0.25, color=BLUE, alpha=0.32))
    left.add_patch(Rectangle((-0.89, -0.09), 1.78, 0.25, color=AMBER, alpha=0.32))
    left.plot([-0.89, 0.89], [0, 0], color=INK, lw=1.4, linestyle=":")
    left.text(0, -0.47, "Overlap extends along the strips", ha="center")
    right.set_title("Locally crossing strips", fontweight="bold", pad=9)
    right.add_patch(Rectangle((-0.89, -0.12), 1.78, 0.24, color=BLUE, alpha=0.32))
    right.add_patch(Rectangle((-0.12, -0.40), 0.24, 0.80, color=AMBER, alpha=0.32))
    right.plot([-0.12, 0.12, 0.12, -0.12, -0.12], [-0.12, -0.12, 0.12, 0.12, -0.12],
               color=INK, lw=1.4, linestyle=":")
    right.text(0, -0.52, "Overlap is confined to the crossing", ha="center")
    save(fig, "strip-geometry")


def crossing():
    rows = []
    for block in re.split(r"(?=^\[model )", R7_LOG.read_text(encoding="utf-8"), flags=re.M)[1:]:
        mass = re.search(r"\bm=(1/\d+) \beta=1\b", block).group(1)
        rainbow = re.search(r"\blambda_me (\d+\.\d+)", block).group(1)
        bound = re.search(r"^\[5/6\] Rayleigh: .* >= (\d+\.\d+)", block, re.M).group(1)
        rows.append((mass, rainbow, bound))
    assert [mass for mass, _, _ in rows] == ["1/100", "1/200"]
    fig, ax = plt.subplots(figsize=(6.6, 2.15))
    fig.subplots_adjust(left=0.16, right=0.97, bottom=0.26, top=0.78)
    ax.axvline(1, color=INK, linestyle=":", lw=1.35)
    ax.set(xlim=(0.971, 1.030), ylim=(-0.6, 1.7), yticks=[1, 0],
           yticklabels=[r"$m=1/100$", r"$m=1/200$"], xlabel="Top pairing eigenvalue")
    ax.text(1.0007, 1.47, "Instability threshold", fontsize=8, color=INK)
    for i, (_, rainbow, bound) in enumerate(rows):
        y = 1 - i
        rb, lo = float(rainbow), float(bound)
        ax.plot(rb, y, marker="o", color=AMBER, fillstyle="none", ms=6, ls="none",
                label="Rainbow only (numerical)" if i == 0 else None)
        ax.plot(lo, y, marker=">", color=BLUE, ms=6, ls="none",
                label="With crossed term (certified lower bound)" if i == 0 else None)
        ax.annotate(rainbow, (rb, y), xytext=(-3, -6), textcoords="offset points", ha="right", va="top", fontsize=7.5)
        ax.annotate(bound, (lo, y), xytext=(4, -6), textcoords="offset points", ha="left", va="top", fontsize=7.5)
    ax.set_xticks([0.98, 0.99, 1.00, 1.01, 1.02, 1.03])
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.06), ncol=2, frameon=False, fontsize=8.5)
    save(fig, "finite-crossing")


if __name__ == "__main__":
    geometry()
    crossing()
