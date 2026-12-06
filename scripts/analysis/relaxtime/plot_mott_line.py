"""Fit and plot the approach of the finite-q bound pole to the normal-gap threshold.

Reads mott_line/pole_threshold_scan.csv + mott_crossing.csv (no new physics),
fits delta_th ~ (q_cross - q)^p near the crossing, and writes
fig_mott_approach.png under figures/ and mott_fit.json under results/.
"""
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[3]
BASE = ROOT / "data/outputs/results/relaxtime/analysis/charged_rpa_phase_backend/q0_reuse_dense_20261205_v1/mott_line"
FIGURES = ROOT / "data/outputs/figures/relaxtime/analysis/charged_rpa_phase_backend/q0_reuse_dense_20261205_v1/mott_line"
scan = pd.read_csv(BASE / "pole_threshold_scan.csv")
cross = pd.read_csv(BASE / "mott_crossing.csv")

fit_rows = []
fig, axes = plt.subplots(1, 2, figsize=(8.2, 3.2))
colors = {"pi_plus": "#1f77b4", "K_plus": "#d62728"}

for (energy, channel), grp in scan.groupby(["sqrt_s_NN_GeV", "channel"]):
    cross_row = cross[(cross["sqrt_s_NN_GeV"] == energy) & (cross["channel"] == channel)].iloc[0]
    qc = 0.5 * (cross_row["q_cross_lo"] + cross_row["q_cross_hi"])
    c = colors[channel]

    # left: pole and threshold trajectories
    rooted = grp[grp["n_roots"] > 0]
    axes[0].plot(rooted["q"], rooted["threshold"], "-", color=c, lw=1.0, alpha=0.6)
    axes[0].plot(rooted["q"], rooted["omega_pole"], "o", color=c, ms=3,
                 label=f"{channel} {energy:g} GeV")
    axes[0].axvline(qc, color=c, ls=":", lw=1.0)

    # right: log-log approach, excluding the point closest to the crossing
    d = rooted[rooted["delta_th"] > 0].copy()
    d["distance"] = qc - d["q"]
    d = d[d["distance"] > 0]
    axes[1].plot(d["distance"], d["delta_th"], "o", color=c, ms=4,
                 label=f"{channel} {energy:g} GeV")

    use = d[d["distance"] > 0.05]
    slope, intercept = np.polyfit(np.log(use["distance"]), np.log(use["delta_th"]), 1)
    rms = float(np.sqrt(np.mean((np.polyval([slope, intercept], np.log(use["distance"])) - np.log(use["delta_th"]))**2)))
    fit_rows.append(dict(sqrt_s_NN_GeV=energy, channel=channel, q_cross=qc,
                         exponent=float(slope), intercept=float(intercept), log_rms=rms,
                         n_points=len(use), delta_th_at_last_root=float(rooted["delta_th"].min())))

axes[0].set_xlabel("$q$ [fm$^{-1}$]")
axes[0].set_ylabel("energy [fm$^{-1}$]")
axes[0].set_title("pole vs threshold (lines: threshold, dots: pole)")
axes[0].legend(frameon=False, fontsize=7)
axes[1].set_xscale("log")
axes[1].set_yscale("log")
axes[1].set_xlabel("$q_{\\rm cross} - q$ [fm$^{-1}$]")
axes[1].set_ylabel("$\\Delta_{\\rm th}$ [fm$^{-1}$]")
axes[1].set_title("threshold approach")
axes[1].legend(frameon=False, fontsize=7)
for ax in axes:
    ax.grid(alpha=0.3)
fig.tight_layout()
FIGURES.mkdir(parents=True, exist_ok=True)
fig.savefig(FIGURES / "fig_mott_approach.png", dpi=150)

fit = pd.DataFrame(fit_rows).sort_values(["channel", "sqrt_s_NN_GeV"])
# NOTE: mott_fit.csv is produced by threshold_geometry.py, which reports the
# windowed effective exponents (including the near-crossing flattening).
print(fit.round(4).to_string(index=False))
