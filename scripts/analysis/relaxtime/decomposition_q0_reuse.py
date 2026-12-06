"""Decompose the direct-finite-q vs q0-reference density difference per shell.

Reads the 20 retained shell audit CSVs of the q0-reuse dense freezeout delivery,
reconstructs the Gauss-Legendre quadrature (qmax = 8.0 inv_fm, nq = 24) from the
stored node positions, verifies that the reconstructed integral reproduces the
stored densities, and then attributes the route difference to

  * momentum bands,
  * spectral components (bound / unitary / landau),
  * channels and to the K/pi ratio numerator and denominator.

No Julia computation is performed; every number comes from the stored audits.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[3]
BASE = ROOT / "data/outputs/results/relaxtime/analysis/charged_rpa_phase_backend/q0_reuse_dense_20261205_v1"
FIGURES = ROOT / "data/outputs/figures/relaxtime/analysis/charged_rpa_phase_backend/q0_reuse_dense_20261205_v1/decomposition"
SHELLS = BASE / "shells"
OUT = BASE / "decomposition"
QMAX = 8.0
NQ = 24
CHANNELS = ["pi_plus", "pi_minus", "K_plus", "K_minus"]


def quadrature() -> tuple[np.ndarray, np.ndarray]:
    x, w = np.polynomial.legendre.leggauss(NQ)
    return QMAX / 2.0 * (x + 1.0), QMAX / 2.0 * w


def load_shells() -> pd.DataFrame:
    frames = []
    for path in sorted(SHELLS.glob("*.csv")):
        df = pd.read_csv(path)
        frames.append(df)
    shells = pd.concat(frames, ignore_index=True)
    shells["sqrt_s_NN_GeV"] = shells["sqrt_s_NN_GeV"].astype(float)
    return shells


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    q, w = quadrature()
    shells = load_shells()
    densities = pd.read_csv(BASE / "densities.csv")
    densities["sqrt_s_NN_GeV"] = densities["sqrt_s_NN_GeV"].astype(float)

    # ---- 0. verify node alignment and the reconstructed integral -------
    node_check = []
    for (e, ch), grp in shells.groupby(["sqrt_s_NN_GeV", "channel"]):
        qs = np.sort(grp["q_inv_fm"].unique())
        node_check.append(np.max(np.abs(qs - q)))
    max_node_err = float(max(node_check))

    shells["weight"] = np.tile(w, len(shells) // NQ) if len(shells) % NQ == 0 else np.nan
    # robust weight assignment: sort by (energy, channel, route, q) and tile
    shells = shells.sort_values(["sqrt_s_NN_GeV", "channel", "route", "q_inv_fm"]).reset_index(drop=True)
    shells["weight"] = np.tile(w, len(shells) // NQ)
    shells["shell_component_sum"] = shells["bound"] + shells["unitary"] + shells["landau"]
    shells["shell_from_components"] = shells["q_inv_fm"] ** 2 / (2 * math.pi**2) * shells["shell_component_sum"]

    recon = (
        shells.assign(w_shell=lambda d: d["weight"] * d["shell_inv_fm2"])
        .groupby(["sqrt_s_NN_GeV", "channel", "route"], as_index=False)["w_shell"]
        .sum()
        .rename(columns={"w_shell": "density_reconstructed"})
    )
    recon = recon.merge(
        densities[["sqrt_s_NN_GeV", "channel", "route", "density_inv_fm3"]],
        on=["sqrt_s_NN_GeV", "channel", "route"],
        how="left",
    )
    recon["rel_err"] = (
        (recon["density_reconstructed"] - recon["density_inv_fm3"]).abs() / recon["density_inv_fm3"].abs()
    )
    max_recon_err = float(recon["rel_err"].max())
    max_shell_err = float(
        ((shells["shell_from_components"] - shells["shell_inv_fm2"]).abs()
         / shells["shell_inv_fm2"].abs().replace(0, np.nan)).max()
    )

    # ---- 1. per-shell difference table --------------------------------
    key = ["sqrt_s_NN_GeV", "channel", "q_inv_fm"]
    comp = ["bound", "unitary", "landau", "shell_inv_fm2"]
    d = shells[shells["route"] == "direct_finite_q"][key + comp + ["weight", "gap_count"]].rename(
        columns={c: f"{c}_direct" for c in comp + ["gap_count"]}
    )
    r = shells[shells["route"] == "q0_lambda_reference"][key + comp + ["gap_count"]].rename(
        columns={c: f"{c}_reference" for c in comp + ["gap_count"]}
    )
    per_shell = d.merge(r, on=key, how="inner", validate="one_to_one")
    for c in comp:
        per_shell[f"delta_{c}"] = per_shell[f"{c}_direct"] - per_shell[f"{c}_reference"]
        per_shell[f"w_delta_{c}"] = per_shell["weight"] * per_shell[f"delta_{c}"]
    per_shell["shell_ratio"] = np.where(
        per_shell["shell_inv_fm2_reference"] != 0,
        per_shell["shell_inv_fm2_direct"] / per_shell["shell_inv_fm2_reference"],
        np.nan,
    )
    # density-space components: shell = q^2/(2 pi^2) * (bound + unitary + landau)
    per_shell["phase_factor"] = per_shell["q_inv_fm"] ** 2 / (2 * math.pi**2)
    for c in comp:
        per_shell[f"w_delta_{c}_density"] = per_shell["phase_factor"] * per_shell[f"w_delta_{c}"]
    per_shell = per_shell.sort_values(["sqrt_s_NN_GeV", "channel", "q_inv_fm"])
    per_shell.to_csv(OUT / "per_shell_delta.csv", index=False)

    # ---- 2. per energy/channel totals and component split -------------
    totals = (
        per_shell.groupby(["sqrt_s_NN_GeV", "channel"], as_index=False)[
            [
                "w_delta_bound_density",
                "w_delta_unitary_density",
                "w_delta_landau_density",
                "w_delta_shell_inv_fm2",
            ]
        ]
        .sum()
    )
    dens = densities.pivot_table(
        index=["sqrt_s_NN_GeV", "channel"], columns="route", values="density_inv_fm3"
    ).reset_index()
    totals = totals.merge(dens, on=["sqrt_s_NN_GeV", "channel"], how="left")
    totals["delta_density"] = totals["direct_finite_q"] - totals["q0_lambda_reference"]
    totals["rel_delta"] = totals["delta_density"] / totals["q0_lambda_reference"]
    totals["component_sum"] = (
        totals["w_delta_bound_density"] + totals["w_delta_unitary_density"] + totals["w_delta_landau_density"]
    )
    totals["component_sum_check"] = totals["component_sum"] - totals["delta_density"]
    totals["direct_vs_reference_integral_check"] = totals["w_delta_shell_inv_fm2"] - totals["delta_density"]
    for c in ["bound", "unitary", "landau"]:
        totals[f"share_{c}"] = totals[f"w_delta_{c}_density"] / totals["delta_density"]
    totals = totals.sort_values(["sqrt_s_NN_GeV", "channel"])
    totals.to_csv(OUT / "per_energy_channel_totals.csv", index=False)

    # ---- 3. momentum-band attribution ---------------------------------
    bands = [0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0001]
    labels = ["0-0.25", "0.25-0.5", "0.5-1", "1-2", "2-4", "4-8"]
    per_shell["q_band"] = pd.cut(per_shell["q_inv_fm"], bins=bands, labels=labels, right=False)
    band = (
        per_shell.groupby(["sqrt_s_NN_GeV", "channel", "q_band"], observed=True, as_index=False)[
            [
                "w_delta_shell_inv_fm2",
                "w_delta_bound_density",
                "w_delta_unitary_density",
                "w_delta_landau_density",
            ]
        ]
        .sum()
    )
    band_tot = band.groupby(["sqrt_s_NN_GeV", "channel"], as_index=False)["w_delta_shell_inv_fm2"].sum().rename(
        columns={"w_delta_shell_inv_fm2": "band_total"}
    )
    band = band.merge(band_tot, on=["sqrt_s_NN_GeV", "channel"])
    band["band_share"] = band["w_delta_shell_inv_fm2"] / band["band_total"]
    band.to_csv(OUT / "band_attribution.csv", index=False)

    # ---- 3b. bound-state persistence across the q grid ----------------
    persistence = []
    for (energy, ch), grp in per_shell.groupby(["sqrt_s_NN_GeV", "channel"]):
        grp = grp.sort_values("q_inv_fm")
        has_root_d = grp["gap_count_direct"] > 0
        has_root_r = grp["gap_count_reference"] > 0
        ref_shell = grp["shell_inv_fm2_reference"] * grp["weight"]
        total_ref = float(ref_shell.sum())
        masked = ~has_root_d
        persistence.append(
            dict(
                sqrt_s_NN_GeV=energy,
                channel=ch,
                nodes_total=len(grp),
                nodes_with_root_direct=int(has_root_d.sum()),
                nodes_with_root_reference=int(has_root_r.sum()),
                q_max_root_direct=float(grp.loc[has_root_d, "q_inv_fm"].max()) if has_root_d.any() else float("nan"),
                q_max_root_reference=float(grp.loc[has_root_r, "q_inv_fm"].max()) if has_root_r.any() else float("nan"),
                reference_density_share_from_nodes_without_direct_root=(
                    float(ref_shell[masked].sum()) / total_ref if total_ref else float("nan")
                ),
                direct_bound_sum=float(grp["bound_direct"].sum()),
                reference_bound_sum=float(grp["bound_reference"].sum()),
            )
        )
    persistence_df = pd.DataFrame(persistence).sort_values(["sqrt_s_NN_GeV", "channel"])
    persistence_df.to_csv(OUT / "root_persistence.csv", index=False)

    # ---- 4. K/pi ratio decomposition ----------------------------------
    ratio_rows = []
    for energy, grp in totals.groupby("sqrt_s_NN_GeV"):
        m = grp.set_index("channel")
        for num, den, tag in (("K_plus", "pi_plus", "Kplus_over_piplus"), ("K_minus", "pi_minus", "Kminus_over_piminus")):
            kd, kr = m.loc[num, "direct_finite_q"], m.loc[num, "q0_lambda_reference"]
            pd_, pr = m.loc[den, "direct_finite_q"], m.loc[den, "q0_lambda_reference"]
            ratio_rows.append(
                dict(
                    sqrt_s_NN_GeV=energy,
                    ratio=tag,
                    ratio_direct=kd / pd_,
                    ratio_reference=kr / pr,
                    ratio_rel_delta=(kd / pd_) / (kr / pr) - 1.0,
                    ln_numerator_change=math.log(kd / kr),
                    ln_denominator_change=math.log(pd_ / pr),
                    ln_ratio_change=math.log((kd / pd_) / (kr / pr)),
                    numerator_rel_change=kd / kr - 1.0,
                    denominator_rel_change=pd_ / pr - 1.0,
                )
            )
    ratio_df = pd.DataFrame(ratio_rows).sort_values(["ratio", "sqrt_s_NN_GeV"])
    ratio_df.to_csv(OUT / "ratio_log_decomposition.csv", index=False)

    # ---- 5. figures ----------------------------------------------------
    plt.rcParams.update({"figure.dpi": 150, "font.size": 8, "axes.grid": True, "grid.alpha": 0.3})
    colors = {"pi_plus": "#1f77b4", "pi_minus": "#17becf", "K_plus": "#d62728", "K_minus": "#ff7f0e"}

    fig, axes = plt.subplots(1, 3, figsize=(9, 2.8), sharey=True)
    for ax, energy in zip(axes, [3.0, 19.6, 200.0]):
        sub = per_shell[per_shell["sqrt_s_NN_GeV"] == energy]
        for ch in CHANNELS:
            s = sub[sub["channel"] == ch]
            ax.plot(s["q_inv_fm"], s["shell_ratio"] - 1.0, marker="o", ms=2, lw=1, color=colors[ch], label=ch)
        ax.set_title(f"$\\sqrt{{s_{{NN}}}}$ = {energy:g} GeV")
        ax.set_xlabel("$q$ [fm$^{-1}$]")
        ax.axhline(0, color="k", lw=0.6)
    axes[0].set_ylabel("shell(direct) / shell(reference) - 1")
    axes[0].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(FIGURES / "fig1_shell_ratio_vs_q.png")
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.0), sharey=False)
    for ax, ch in zip(axes, ["pi_plus", "K_plus"]):
        for energy, style in zip([3.0, 19.6, 200.0], ["-", "--", ":"]):
            s = per_shell[(per_shell["sqrt_s_NN_GeV"] == energy) & (per_shell["channel"] == ch)].sort_values("q_inv_fm")
            cum = np.cumsum(s["w_delta_shell_inv_fm2"].to_numpy())
            total = cum[-1]
            ax.plot(s["q_inv_fm"], cum / total, style, lw=1.2, label=f"{energy:g} GeV")
        ax.set_title(ch)
        ax.set_xlabel("$q$ [fm$^{-1}$]")
        ax.set_ylabel("cumulative share of $\\Delta\\rho$")
        ax.legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(FIGURES / "fig2_cumulative_share.png")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(4.6, 3.0))
    energies = sorted(totals["sqrt_s_NN_GeV"].unique())
    width = 0.26
    for i, (ch, comp_) in enumerate([("pi_plus", "bound"), ("K_plus", "bound"), ("K_plus", "unitary")]):
        s = totals[totals["channel"] == ch].sort_values("sqrt_s_NN_GeV")
        ax.bar(np.arange(len(energies)) + (i - 1) * width, s[f"share_{comp_}"].to_numpy(), width, label=f"{ch}:{comp_}")
    ax.set_xticks(np.arange(len(energies)))
    ax.set_xticklabels([f"{e:g}" for e in energies], rotation=45)
    ax.set_xlabel("$\\sqrt{s_{NN}}$ [GeV]")
    ax.set_ylabel("share of $\\Delta\\rho$")
    ax.legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(FIGURES / "fig3_component_share.png")
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.0), sharey=True)
    for ax, energy in zip(axes, [3.0, 200.0]):
        sub = per_shell[per_shell["sqrt_s_NN_GeV"] == energy]
        for ch, color in (("pi_plus", "#1f77b4"), ("K_plus", "#d62728")):
            s = sub[sub["channel"] == ch].sort_values("q_inv_fm")
            ax.plot(s["q_inv_fm"], s["bound_direct"], "-", lw=1.2, color=color, label=f"{ch} direct")
            ax.plot(s["q_inv_fm"], s["bound_reference"], "--", lw=1.2, color=color, label=f"{ch} reference")
        ax.set_title(f"$\\sqrt{{s_{{NN}}}}$ = {energy:g} GeV")
        ax.set_xlabel("$q$ [fm$^{-1}$]")
        ax.set_yscale("log")
    axes[0].set_ylabel("bound-state term")
    axes[0].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(FIGURES / "fig5_bound_term_vs_q.png")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(4.4, 3.0))
    for tag, color in (("Kplus_over_piplus", "#d62728"), ("Kminus_over_piminus", "#ff7f0e")):
        s = ratio_df[ratio_df["ratio"] == tag].sort_values("sqrt_s_NN_GeV")
        ax.plot(s["sqrt_s_NN_GeV"], 100 * s["ratio_rel_delta"], marker="o", ms=3, color=color, label=tag)
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xscale("log")
    ax.set_xlabel("$\\sqrt{s_{NN}}$ [GeV]")
    ax.set_ylabel("ratio(direct)/ratio(reference) - 1 [%]")
    ax.legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(FIGURES / "fig4_ratio_deviation.png")
    plt.close(fig)

    # ---- 6. summary ----------------------------------------------------
    summary = dict(
        max_node_position_error=max_node_err,
        max_density_reconstruction_rel_error=max_recon_err,
        max_shell_component_rel_error=max_shell_err,
        ratio_deviation_percent={
            row["ratio"]: {f"{e:g}": round(100 * v, 3) for e, v in
                           zip(ratio_df[ratio_df["ratio"] == row["ratio"]]["sqrt_s_NN_GeV"],
                               ratio_df[ratio_df["ratio"] == row["ratio"]]["ratio_rel_delta"])}
            for _, row in ratio_df.drop_duplicates("ratio").iterrows()
        },
        band_share_pi_plus={f"{e:g}": dict(zip(
            band[(band["sqrt_s_NN_GeV"] == e) & (band["channel"] == "pi_plus")]["q_band"].astype(str),
            np.round(band[(band["sqrt_s_NN_GeV"] == e) & (band["channel"] == "pi_plus")]["band_share"].to_numpy(), 4),
        )) for e in energies},
        component_share_pi_plus={f"{e:g}": dict(zip(
            ["bound", "unitary", "landau"],
            [round(float(totals[(totals["sqrt_s_NN_GeV"] == e) & (totals["channel"] == "pi_plus")][f"share_{c}"].iloc[0]), 4)
             for c in ["bound", "unitary", "landau"]],
        )) for e in energies},
        root_persistence_pi_plus={f"{e:g}": dict(
            nodes_with_root_direct=int(persistence_df[(persistence_df["sqrt_s_NN_GeV"] == e) & (persistence_df["channel"] == "pi_plus")]["nodes_with_root_direct"].iloc[0]),
            nodes_with_root_reference=int(persistence_df[(persistence_df["sqrt_s_NN_GeV"] == e) & (persistence_df["channel"] == "pi_plus")]["nodes_with_root_reference"].iloc[0]),
            q_max_root_direct=round(float(persistence_df[(persistence_df["sqrt_s_NN_GeV"] == e) & (persistence_df["channel"] == "pi_plus")]["q_max_root_direct"].iloc[0]), 4),
            reference_share_from_nodes_without_direct_root=round(float(persistence_df[(persistence_df["sqrt_s_NN_GeV"] == e) & (persistence_df["channel"] == "pi_plus")]["reference_density_share_from_nodes_without_direct_root"].iloc[0]), 4),
        ) for e in energies},
    )
    (OUT / "decomposition_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False))

    print(json.dumps(summary, indent=2, ensure_ascii=False))
    print("\ncomponent share check (max |sum(components) - delta| / |delta|):",
          float((totals["component_sum_check"].abs() / totals["delta_density"].abs()).max()))


if __name__ == "__main__":
    main()
