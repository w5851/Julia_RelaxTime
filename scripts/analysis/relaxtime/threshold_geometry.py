"""K/pi threshold geometry and bound-energy separation at fixed backgrounds.

Two questions, no new physics:
  A. how do the two-body thresholds omega_th(q) and the certified poles
     omega_pole(q) differ between pi+ and K+ in the same freeze-out background;
  B. how much of the critical-momentum difference comes from threshold geometry
     versus from the pole dispersion itself.

Because delta_th = omega_th - omega_pole,

    delta_th^K - delta_th^pi = [omega_th^K - omega_th^pi] - [omega_pole^K - omega_pole^pi],

so the threshold term and the pole term separate exactly.

The fit of delta_th ~ C (q_cross - q)^p is reported over several distance windows
because the near-crossing samples flatten at the root-certification floor; the
exponent is therefore a window-dependent effective slope, not a scaling law.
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
asym_path = BASE / "asymptotic_scan.csv"
asym = pd.read_csv(asym_path) if asym_path.exists() else scan.iloc[0:0]
cross = pd.read_csv(BASE / "mott_crossing.csv")

rooted = pd.concat([scan[scan["n_roots"] > 0], asym[asym["n_roots"] > 0]], ignore_index=True)
rooted = rooted.drop_duplicates(subset=["sqrt_s_NN_GeV", "channel", "q"])

def qcross(energy, channel):
    r = cross[(cross["sqrt_s_NN_GeV"] == energy) & (cross["channel"] == channel)].iloc[0]
    return 0.5 * (r["q_cross_lo"] + r["q_cross_hi"])

WINDOWS = {
    "all_rooted": (0.0, np.inf),
    "cut_0.05": (0.05, np.inf),
    "mid_0.02_0.5": (0.02, 0.5),
    "near_0.001_0.02": (0.0009, 0.02),
}

fit_rows = []
for (energy, channel), grp in rooted.groupby(["sqrt_s_NN_GeV", "channel"]):
    qc = qcross(energy, channel)
    d = grp[grp["delta_th"] > 0].copy()
    d["distance"] = qc - d["q"]
    d = d[d["distance"] > 0]
    for name, (lo, hi) in WINDOWS.items():
        sub = d[(d["distance"] > lo) & (d["distance"] <= hi)]
        if len(sub) < 3:
            continue
        slope, intercept = np.polyfit(np.log(sub["distance"]), np.log(sub["delta_th"]), 1)
        resid = np.polyval([slope, intercept], np.log(sub["distance"])) - np.log(sub["delta_th"])
        fit_rows.append(dict(sqrt_s_NN_GeV=energy, channel=channel, window=name,
                             exponent=float(slope), log_rms=float(np.sqrt(np.mean(resid**2))),
                             n_points=len(sub), distance_min=float(sub["distance"].min()),
                             distance_max=float(sub["distance"].max()), q_cross=float(qc)))
fit = pd.DataFrame(fit_rows).sort_values(["channel", "sqrt_s_NN_GeV", "window"])
fit.to_csv(BASE / "mott_fit.csv", index=False)

# ------------------------------------------------- threshold geometry table
wide = scan.pivot_table(index=["sqrt_s_NN_GeV", "q"], columns="channel",
                        values=["threshold", "omega_pole", "delta_th"], aggfunc="first")
wide = wide.dropna(subset=[("threshold", "pi_plus"), ("threshold", "K_plus")]).reset_index()
geo = pd.DataFrame({
    "sqrt_s_NN_GeV": wide[("sqrt_s_NN_GeV", "")],
    "q": wide[("q", "")],
    "omega_th_pi": wide[("threshold", "pi_plus")],
    "omega_th_K": wide[("threshold", "K_plus")],
    "omega_pole_pi": wide[("omega_pole", "pi_plus")],
    "omega_pole_K": wide[("omega_pole", "K_plus")],
    "delta_th_pi": wide[("delta_th", "pi_plus")],
    "delta_th_K": wide[("delta_th", "K_plus")],
})
geo["threshold_difference"] = geo["omega_th_K"] - geo["omega_th_pi"]
geo["pole_difference"] = geo["omega_pole_K"] - geo["omega_pole_pi"]
geo["delta_difference"] = geo["delta_th_K"] - geo["delta_th_pi"]
geo["decomposition_residual"] = (geo["threshold_difference"] - geo["pole_difference"]) - geo["delta_difference"]
geo.to_csv(BASE / "threshold_geometry.csv", index=False)
max_check = float(geo["decomposition_residual"].abs().max())

# ------------------------------------------------------------------ figure
plt.rcParams.update({"figure.dpi": 150, "font.size": 8, "axes.grid": True, "grid.alpha": 0.3})
colors = {"pi_plus": "#1f77b4", "K_plus": "#d62728"}
labels = {"pi_plus": r"$\pi^+$", "K_plus": r"$K^+$"}
fig, axes = plt.subplots(2, 2, figsize=(8.4, 6.2))

for col, energy in enumerate([200.0, 19.6]):
    sub = scan[scan["sqrt_s_NN_GeV"] == energy]
    for channel in ("pi_plus", "K_plus"):
        s = sub[(sub["channel"] == channel) & (sub["n_roots"] > 0)].sort_values("q")
        c = colors[channel]
        qc = qcross(energy, channel)
        ax = axes[0, col]
        ax.plot(s["q"], s["threshold"], "-", color=c, lw=1.2, label=rf"$\omega_{{\rm th}}$, {labels[channel]}")
        ax.plot(s["q"], s["omega_pole"], "o", ms=3, color=c, label=rf"$\omega_{{\rm pole}}$, {labels[channel]}")
        ax.axvline(qc, color=c, ls=":", lw=1.0)

        d = rooted[(rooted["sqrt_s_NN_GeV"] == energy) & (rooted["channel"] == channel)].copy()
        d["distance"] = qc - d["q"]
        d = d[(d["distance"] > 0) & (d["delta_th"] > 0)].sort_values("distance")
        axes[1, col].plot(d["distance"], d["delta_th"], "o-", ms=3, lw=1.0, color=c,
                          label=rf"$\Delta_{{\rm th}}$, {labels[channel]}")

    qline = "\n".join([rf"$q_{{\rm cross}}({labels[ch]})={qcross(energy, ch):.3f}$" for ch in ("pi_plus", "K_plus")])
    ax = axes[0, col]
    ax.text(0.02, 0.97, qline, transform=ax.transAxes, fontsize=6.6, va="top")
    ax.set_title(rf"$\sqrt{{s_{{NN}}}}$ = {energy:g} GeV")
    ax.set_ylabel("energy [fm$^{-1}$]")
    ax.set_xlabel("$q$ [fm$^{-1}$]")
    ax.legend(frameon=False, fontsize=6.3, loc="lower right")

    ax = axes[1, col]
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$q_{\rm cross}-q$ [fm$^{-1}$]")
    ax.set_ylabel(r"$\Delta_{\rm th}$ [fm$^{-1}$]")
    ax.legend(frameon=False, fontsize=6.5, loc="lower right")
    ax.axhline(1e-6, color="k", lw=0.6, ls="--")
    ax.text(0.97, 0.16, "certification floor ~1e-6", transform=ax.transAxes, fontsize=6.0, ha="right")

    g = geo[geo["sqrt_s_NN_GeV"] == energy]
    if len(g):
        ref = g.dropna(subset=["pole_difference"]).iloc[-1]
        axes[1, col].text(0.03, 0.97,
            f"at q={ref['q']:.1f}: threshold diff {ref['threshold_difference']:.3f},\n"
            f"pole diff {ref['pole_difference']:.3f}, residual {ref['delta_difference']:.4f}",
            transform=axes[1, col].transAxes, fontsize=6.0, va="top")

fig.tight_layout()
FIGURES.mkdir(parents=True, exist_ok=True)
fig.savefig(FIGURES / "fig_threshold_geometry.png", dpi=150)

pd.set_option("display.width", 200)
print(fit.round(4).to_string(index=False))
print(f"\nexact decomposition check (max |residual|): {max_check:.3e}")
print(geo[["sqrt_s_NN_GeV", "q", "omega_th_pi", "omega_th_K", "omega_pole_pi", "omega_pole_K",
           "threshold_difference", "pole_difference", "delta_difference"]].round(4).to_string(index=False))


