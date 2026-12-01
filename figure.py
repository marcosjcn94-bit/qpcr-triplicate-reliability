"""Render the main results and an audit view of the fluorescence curves."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from audit import baseline, CYCLES, read_plate
from extract import LEVELS

OUT = Path("results")
BLUE, ORANGE, GREY = "#187388", "#AA4B23", "#D2DAE0"
plt.rcParams.update({"font.family": "DejaVu Sans", "axes.spines.top": False,
                     "axes.spines.right": False, "axes.labelcolor": "#24354A"})


def build():
    groups = pd.read_csv(OUT / "groups.csv")
    paired = pd.read_csv(OUT / "paired.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.5), layout="constrained")
    fig.suptitle("Dropping a well can help or harm", x=.02, ha="left",
                 fontsize=18, weight="bold", color="#14283D")
    paired = paired.query("rule == 'drop_1' and subset == 'all'")
    left = np.zeros(4)
    for name, color in (("improved", BLUE), ("worse", ORANGE), ("tied", GREY)):
        width = paired[name].to_numpy() * 100
        axes[0].barh(range(4), width, left=left, color=color, label=name.title())
        left += width
    axes[0].set_yticks(range(4), [f"{level:,}" for level in LEVELS])
    axes[0].invert_yaxis()
    axes[0].set(xlim=(0, 100), xlabel="Share of all triplicates (%)", ylabel="Nominal copies",
                title="Drop at >1 Cq vs. mean of three")
    axes[0].legend(loc="lower center", bbox_to_anchor=(.5, -0.28), ncol=3, frameon=False)
    for level, marker in zip(LEVELS, ("o", "s", "^", "D")):
        subset = groups[(groups.copies == level) & (groups.rule == "mean")]
        axes[1].plot(subset.wells, subset.p90_abs_log2, marker=marker, label=f"{level:,}")
    axes[1].set(xticks=[1, 3, 6], xlabel="Wells averaged", ylabel="90th percentile absolute log₂ error",
                title="Upper-tail error by replicate count")
    axes[1].legend(title="Nominal copies", frameon=False, ncol=2)
    fig.savefig(OUT / "triplicates.png", dpi=180)
    plt.close(fig)

    plate = read_plate("data/plate.csv")
    calibration = pd.read_csv(OUT / "calibration.csv").iloc[0]
    fig, axes = plt.subplots(1, 5, figsize=(13, 3.0), sharey=True, layout="constrained")
    for ax, level in zip(axes, (0, *LEVELS)):
        samples = plate.loc[plate.copies.eq(level), CYCLES]
        for well, values in samples.iterrows():
            marked = (well == "A1" or well == "F9")
            ax.plot(range(1, 46), baseline(values.to_numpy()), color=ORANGE if marked else BLUE,
                    alpha=1 if marked else .13, lw=1.6 if marked else .7, zorder=5 if marked else 2)
        ax.axhline(calibration.threshold, ls="--", color="black", lw=.8)
        ax.set(title="Controls" if level == 0 else f"{level:,} copies", xlabel="Cycle")
    axes[0].set_ylabel("Baseline-corrected fluorescence")
    fig.savefig(OUT / "curves.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    build()
