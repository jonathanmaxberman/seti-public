"""Stage 2 summary figure: where the W3/W4 excess sits relative to each star (2010 epoch)."""
import json
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from matplotlib.lines import Line2D

ROOT = Path(__file__).parent
C = pd.read_csv(ROOT / "results" / "candidates.csv").set_index("name")
NB = pd.read_csv(ROOT / "results" / "deep_optical_neighbours.csv")
NB = NB[(NB.kind == "cand") & (NB.type != "PSF")]
REG = json.load(open(ROOT / "results" / "registration.json"))
SYS2 = REG["W3"][REG["choice"]]["star_mean_scatter"] ** 2
SC2 = json.load(open(ROOT / "results" / "err_scale.json"))["scale"] ** 2
INK, INK2, GRID, BLUE, ORANGE, AQUA = "#191919", "#666666", "#e6e6e6", "#257de0", "#f47230", "#00b894"
S95 = np.sqrt(5.991)


def ellipse(ax, x, y, cov, **kw):
    w, v = np.linalg.eigh(cov)  # columns of v are eigenvectors in (E, N)
    ang = np.degrees(np.arctan2(v[1, 1], v[0, 1]))
    ax.add_patch(Ellipse((x, y), 2 * S95 * np.sqrt(w[1]), 2 * S95 * np.sqrt(w[0]), angle=ang, fill=False, **kw))


fig, axs = plt.subplots(2, 5, figsize=(15, 7.6), sharex=True, sharey=True)
for ax, (n, r) in zip(axs.ravel(), C.iterrows()):
    ax.axhline(0, color=GRID, lw=0.8, zorder=0); ax.axvline(0, color=GRID, lw=0.8, zorder=0)
    nb = NB[NB.name == n]
    ax.scatter(nb.dE, nb.dN, s=60, facecolor="none", edgecolor=AQUA, lw=2, zorder=2)
    ax.plot(0, 0, marker="*", ms=14, color=INK, zorder=4, ls="none")
    if isinstance(r.truth, str):
        ax.plot(r.truth_dE, r.truth_dN, marker="D", ms=8, color=ORANGE, mec="white", mew=1.5, zorder=5, ls="none")
    bad = (r.red_chi2 > 2) or not np.isfinite(r.cEE)
    if np.isfinite(r.cEE):
        cur = np.array([[r.cEE, r.cEN], [r.cEN, r.cNN]])
        ellipse(ax, r.dE, r.dN, cur * SC2 + np.eye(2) * SYS2, color=BLUE, lw=2, zorder=3)
        ellipse(ax, r.dE, r.dN, cur + np.eye(2) * SYS2, color=BLUE, lw=1.2, ls=(0, (3, 2)), zorder=3)
    ax.plot(r.dE, r.dN, marker="o", ms=8, color=BLUE, mec="white", mew=1.5, zorder=6, ls="none")
    snr = r.Fe3 / r.sFe3
    if bad:
        txt = f"field unreliable\n(reduced χ² {r.red_chi2:.0f})"
    else:
        txt = f"χ² off-star {r.chi2_off:.1f} / {r.chi2_off_raw:.1f}\nW3 excess {snr:.0f}σ"
    ax.set_title(txt, loc="right", fontsize=8.5, color=INK2)
    ax.set_title(n, loc="left", fontsize=13, color=INK, fontweight="bold")
    ax.set_xlim(6, -6); ax.set_ylim(-6, 6); ax.set_aspect("equal")
    for s in ax.spines.values(): s.set_color("#cccccc")
    ax.tick_params(colors=INK2, labelsize=8)
for ax in axs[1]: ax.set_xlabel("ΔE (arcsec, east left)", color=INK2, fontsize=9)
for ax in axs[:, 0]: ax.set_ylabel("ΔN (arcsec)", color=INK2, fontsize=9)
h = [Line2D([], [], marker="*", ms=12, color=INK, ls="none", label="star (Gaia, at 2010 WISE epoch)"),
     Line2D([], [], marker="o", ms=8, color=BLUE, mec="white", ls="none", label="fitted W3+W4 excess"),
     Line2D([], [], color=BLUE, lw=2, label="95% region, conservative errors"),
     Line2D([], [], color=BLUE, lw=1.2, ls=(0, (3, 2)), label="95% region, unscaled errors"),
     Line2D([], [], marker="o", ms=8, mfc="none", mec=AQUA, mew=2, ls="none", label="Legacy Survey DR10 galaxy"),
     Line2D([], [], marker="D", ms=7, color=ORANGE, ls="none", label="known contaminant (C: VMC, D: JWST)")]
fig.legend(handles=h, loc="lower center", ncol=3, frameon=False, fontsize=9.5, labelcolor=INK)
fig.suptitle("Hephaistos candidates: is the mid-infrared excess on the star? (WISE single exposures, two-source fit; exploratory)",
             fontsize=12.5, color=INK, x=0.01, ha="left")
fig.text(0.01, 0.925, "χ² off-star: conservative / unscaled errors; > 11.8 means the excess is offset from the star at p < 0.003.",
         fontsize=9, color=INK2)
fig.tight_layout(rect=(0, 0.1, 1, 0.92)); fig.subplots_adjust(hspace=0.42)
fig.savefig(ROOT / "results" / "stage2_summary.png", dpi=150)
print("saved")
