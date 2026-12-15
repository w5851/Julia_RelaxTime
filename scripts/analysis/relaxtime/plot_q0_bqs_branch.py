"""Publish the verified BQS background and ratio pair with the reviewed APS styles."""
from __future__ import annotations
import argparse
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scripts.analysis.relaxtime import plot_q0_charge_pair as base
from scripts.analysis.relaxtime import plot_q0_charge_pair_v2 as pair
from scripts.analysis.relaxtime import plot_q0_thermal_background as thermal
from scripts.plotting.plot_meta import direct_input_records, deliver_figure

CASE = "q0_bqs_branch_20261215_v1"
FIGURES = ROOT / "data/outputs/figures/relaxtime/meson_density"
TABLE_SHA = "fa928e487e3cc1f36dbb9c0e457ca8607adfe310933ec2140e4c09f6154a59d9"


def inputs(folder):
    table = folder / "freezeout_ratios.csv"
    source = [table, folder / "manifest.json", folder / "run.json"]
    manifest, run = [json.loads(path.read_bytes()) for path in source[1:]]
    base.require(run["branch_policy"] == "verified" and run["scan_identity"] == manifest["scan_identity"],
                 "different solve or policy")
    base.require(base.sha256_file(table) == TABLE_SHA == manifest["outputs"][table.name],
                 "not the checked 20261215 table; version new inputs explicitly")
    base.require(base.sha256_file(source[2]) == manifest["outputs"]["run.json"], "run drift")
    model = base.read_rows(table)
    values = []
    for name in base.PROFILES:
        rows = [r for r in model if r["profile_name"] == name]
        base.require([float(r[base.ENERGY]) for r in rows] == run["energies"], "unexpected grid")
        for r in rows:
            e, t, b, q, s, resid = [float(r[k]) for k in
                (base.ENERGY, "T_MeV", "muB_MeV", "muQ_MeV", "muS_MeV", "background_residual")]
            base.require(all(math.isfinite(x) for x in (e, t, b, q, s, resid))
                         and 0 <= resid <= 1e-7, "BQS failure")
            base.require(r["density_route"] == base.ROUTE and
                         all(base.boolean(r[f"{k}_passed"]) for k in ("plus", "minus", "paired")),
                         "unpaired or inconsistent reference")
            for sign, ratio in base.RATIOS.items():
                actual = float(r[f"K_{sign}_density_inv_fm3"]) / float(r[f"pi_{sign}_density_inv_fm3"])
                base.require(math.isclose(actual, float(r[ratio]), rel_tol=1e-12), "ratio mismatch")
            if e <= pair.WINDOW_MAX_GEV:
                values.append(dict(profile_name=name, E_GeV=e, T_MeV=t, muB_MeV=b,
                                   mu_pi_plus_MeV=q, mu_K_plus_MeV=q+s))
    base.require(len(model) == 100 and len(values) == 88, "missing model point")
    registry = json.loads(base.REGISTER.read_bytes())
    experiments = [base.EXPERIMENTAL_TABLE, base.REGISTER, base.ROOT / registry["positive_index"]["path"],
                   *(base.ROOT / x["path"] for x in registry["hepdata"])]
    base.require(base.EXPERIMENTAL_TABLE.read_bytes() == base.experiment_bytes(base.paired_experiments()),
                 "experimental observations are not reproducible")
    measured = base.read_rows(base.EXPERIMENTAL_TABLE)
    base.require(len(measured) == 28, "unexpected experimental coverage")
    base.check_extent(model, measured)
    return model, measured, values, direct_input_records(source), direct_input_records(source + experiments)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, default=base.RESULTS / CASE)
    p.add_argument("--output-root", type=Path, default=FIGURES)
    args = p.parse_args()
    model, measured, values, direct, with_data = inputs(args.input)
    figures = [
        ("q0_thermal_background_20261215_v2", "q0_thermal_background", direct,
         lambda: thermal.figure_one(values)),
        ("q0_charge_pair_20261215_v3", "kpi_charge_pair_freezeout", with_data,
         lambda: pair.render(model, measured, thermal.PROFILE)),
    ]
    for name, _, _, _ in figures:
        if (args.output_root / name).exists():
            raise FileExistsError(args.output_root / name)
    for name, key, records, render in figures:
        fig, access = render()
        try:
            print(deliver_figure(fig, args.output_root / name, thermal.PROFILE, figure_id=key,
                                 prescription_id=base.ROUTE, direct_inputs=records, accessibility=access))
        finally:
            plt.close(fig)


if __name__ == "__main__":
    main()
