"""Plot the latest run from each validation case after validate.py."""

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from datasets import ROOT

NAVY, GREEN, RUST = "#183149", "#087D78", "#B35422"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "text.color": NAVY,
        "font.size": 11,
        "axes.labelcolor": NAVY,
        "xtick.color": NAVY,
        "ytick.color": NAVY,
    }
)
fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.7))
fig.subplots_adjust(left=0.059, right=0.979, top=0.705, bottom=0.24, wspace=0.25)
fig.text(0.058, 0.89, "Why IonCLI withheld the diffusion coefficient", weight="bold", size=19)
fig.text(
    0.058,
    0.802,
    "Mean squared displacement in three samples from two fixed-cell simulations",
    size=12,
    color="#465F76",
)
for ax, case, label in zip(
    axes,
    ["Na_short", "Na_full", "Li_full"],
    [
        "Na   /   500 K   /   2,000 frames",
        "Na   /   500 K   /   25,000 frames",
        "Li   /   650 K   /   5,000 frames",
    ],
):
    path = max(
        (ROOT / "local" / case / "runs").glob("*/manifest.json"), key=lambda p: p.stat().st_mtime_ns
    )
    r = json.loads(path.with_name("result.json").read_bytes())
    t = np.array(r["lags_ps"])
    y = np.array(r["msd_A2"])
    fit = r["diagnostics"]["primary"]
    indices = r["fit_indices"]
    ax.axvspan(*r["fit_window_ps"], color="#DCF0ED", zorder=-2)
    ax.plot(t, y, "o-", color=GREEN, ms=3.8, lw=1.7)
    ax.plot(
        t[indices], fit["slope_A2_ps"] * t[indices] + fit["intercept_A2"], "--", color=RUST, lw=1.7
    )
    ax.set(xlim=(0, t.max() * 1.03), ylim=(0, y.max() * 1.32), xlabel="Lag (ps)")
    status = r["status"].replace("_", " ").upper()
    ax.text(
        0.04,
        0.87,
        f"{status}     α = {r['alpha']:.3f}",
        transform=ax.transAxes,
        fontsize=10,
        weight="bold",
        bbox={"facecolor": "white", "alpha": 0.92, "edgecolor": "none", "pad": 3},
        color=RUST if case == "Na_short" else NAVY,
    )
    ax.set_title(label, loc="left", fontsize=12, color=NAVY, pad=9)
    ax.spines[["top", "right"]].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#8C9EAE")
    ax.grid(axis="y", lw=0.7, color="#C7D5E1")
    ax.set_axisbelow(True)
axes[0].set_ylabel("MSD (Å²)")
fig.text(
    0.058,
    0.052,
    "Dots show computed MSD. Shading marks the primary fit window. The dashed line is the free-intercept fit. The axes vary by panel.",
    size=10.8,
    color="#465F76",
)
fig.savefig(ROOT.parent / "docs" / "validation.png", dpi=130, facecolor="white")
