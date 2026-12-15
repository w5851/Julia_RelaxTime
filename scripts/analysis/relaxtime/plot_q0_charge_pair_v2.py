"""Reviewed two-panel charge comparison for 6.75-inch placement.

Show the actual model vertices through 200 GeV, not an extrapolation to the
frame edge. All 28 experimental pairs and all v1 source data are retained.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.analysis.relaxtime import plot_q0_charge_pair as base
from scripts.plotting.plot_accessibility import accessibility_record
from scripts.plotting.plot_meta import deliver_figure, direct_input_records
from scripts.plotting.plot_style import configure_axis_ticks, figure_size_inches, load_profile, style_context

OUT = ROOT / "data/outputs/figures/relaxtime/meson_density/q0_charge_pair_20261214_v2"
# size_override_reason: taller panels separate closely spaced measured ratios
# and allow both shared keys to fit inside the axes without obscuring data.
HEIGHT_IN = 5.45
WINDOW_MAX_GEV = 200.0
REVIEW_SHA = "8188cd28d2a890110ead625b5319930c526389627c742929aa96c2cf6cc2a54e"
# The two Au+Au points at a given energy can be near coincident. Draw a larger
# open symbol behind the compact filled one; no shifts in energy or ratio.
#    system   acceptance   marker      ink     size   z-order
SYMBOLS = (
    ("Au+Au", "midrapidity", "o", "#891D47", 3.9, 6),
    ("Au+Au", "4pi", "D", "#007568", 5.9, 4),
    ("Pb+Pb", "midrapidity", "s", "#171717", 4.7, 5),
    ("Pb+Pb", "4pi", "^", "#5C4B97", 7.4, 4),
)


def load_inputs():
    run = base.RESULTS / base.CASE
    register = json.loads(base.REGISTER.read_text(encoding="utf-8"))
    # Record the same direct inputs as v1. The v1 index only checks identity;
    # it is not a source of values, selections or styles.
    inputs = direct_input_records([
        run / "freezeout_ratios.csv", run / "manifest.json", run / "run.json",
        base.FROZEN, base.FROZEN.with_name("run.json"), base.FROZEN.with_name("manifest.json"),
        base.EXPERIMENTAL_TABLE, base.REGISTER, ROOT / register["positive_index"]["path"],
        *(ROOT / item["path"] for item in register["hepdata"]),
    ])
    old = json.loads((base.FIGURE / "plot_meta.json").read_text(encoding="utf-8"))
    base.require(inputs == old["direct_inputs"], "v1 input set or hashes changed")
    base.require(base.EXPERIMENTAL_TABLE.read_bytes() == base.experiment_bytes(base.paired_experiments()),
                 "experimental rows no longer reproduce from source")
    model = base.load_model(run)
    measurements = base.read_rows(base.EXPERIMENTAL_TABLE)
    base.check_extent(model, measurements)
    base.require(len(measurements) == 28 and
                 max(float(r[base.ENERGY]) for r in measurements) == WINDOW_MAX_GEV,
                 "unexpected experimental coverage")
    for profile in base.PROFILES:
        energies = [float(r[base.ENERGY]) for r in model if r["profile_name"] == profile]
        visible = [energy for energy in energies if energy <= WINDOW_MAX_GEV]
        base.require(len(energies) == 50 and energies[-1] == 5020.0 and len(visible) == 44
                     and visible[0] == 2.35 and visible[-1] == WINDOW_MAX_GEV,
                     f"grid changed for {profile}")
    return model, measurements, inputs


def keys_and_series(measurements):
    from matplotlib.lines import Line2D

    curves = base.CURVE_STYLES.select(base.PROFILES)
    models = [Line2D([], [], **s.plot_kwargs(), lw=1.6, label=base.PROFILE_LABELS[s.series_id])
              for s in curves]
    encodings = [dict(value=s.series_id, color=s.color, noncolor_encoding=s.linestyle)
                 for s in curves]
    observations, data = [], []
    for system, phase, shape, color, size, order in SYMBOLS:
        mid = phase == "midrapidity"
        label = f"{system}, " + ("mid-y" if mid else r"$4\pi$")
        style = dict(marker=shape, color=color, markersize=size, linestyle="none",
                     markeredgecolor="#FFFFFF" if mid else color,
                     markeredgewidth=.42 if mid else .95, markerfacecolor=color if mid else "none")
        selected = [r for r in measurements if (r["system"], r["acceptance"]) == (system, phase)]
        observations.append((selected, style, order))
        data.append(Line2D([], [], **style, label=label))
        encodings.append(dict(value=label, color=color, noncolor_encoding=f"{shape}-{phase}"))
    mapped = [r["id"] for rows, _, _ in observations for r in rows]
    base.require(len(mapped) == len(set(mapped)) == len(measurements), "incomplete data key")
    access = accessibility_record(encodings, backgrounds=["#FFFFFF"], background_scope="white axes")
    return curves, observations, models, data, access


def render(model, measurements, profile):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, FuncFormatter

    curves, observations, models, data, access = keys_and_series(measurements)
    width, _ = figure_size_inches(profile, "double_column")
    with style_context(profile) as context:
        fig, axes = plt.subplots(nrows=2, sharex=True, sharey=True, figsize=(width, HEIGHT_IN))
        context.bind(fig)
        fig.subplots_adjust(left=.143, right=.958, bottom=.122, top=.979, hspace=.068)
        for ax, (sign, field), label, charge in zip(axes, base.RATIOS.items(), ("a", "b"), ("+", "-")):
            for name in curves:
                rows = [r for r in model if r["profile_name"] == name.series_id
                        and float(r[base.ENERGY]) <= WINDOW_MAX_GEV]
                # base.load_model returns rows sorted by profile and energy.
                x = [float(r[base.ENERGY]) for r in rows]
                y = [float(r[field]) if base.boolean(r[f"{sign}_passed"]) else math.nan for r in rows]
                ax.plot(x, y, **name.plot_kwargs(), linewidth=1.6, zorder=2)
            for rows, style, order in observations:
                x = [float(r[base.ENERGY]) for r in rows]
                y = [float(r[field]) for r in rows]
                err = [[float(r[f"{sign}_error_{side}"]) for r in rows] for side in ("low", "high")]
                bars = ax.errorbar(x, y, yerr=err, **style, elinewidth=.8, capsize=2.25,
                                   capthick=.75, zorder=3)
                bars.lines[0].set_zorder(order)
            ax.set_xscale("log")
            ax.set_xlim(2.08, 240.)
            ax.set_ylim(*base.YLIM)
            ax.xaxis.set_major_locator(FixedLocator([3, 5, 10, 20, 50, 100, 200]))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
            ax.yaxis.set_major_locator(FixedLocator([0., .1, .2, .3, .4]))
            ax.set_ylabel(rf"$K^{charge}/\pi^{charge}$", labelpad=5)
            ax.text(.972, .94, f"({label})", transform=ax.transAxes, va="top", ha="right")
            configure_axis_ticks(ax, profile)
        axes[1].set_xlabel(r"$\sqrt{s_{NN}}\;(\mathrm{GeV})$", fontsize=14, labelpad=3)
        key = dict(ncols=2, frameon=False, borderaxespad=0, borderpad=.1,
                   labelspacing=.23, columnspacing=1.35)
        axes[0].legend(handles=models, loc="lower center", bbox_to_anchor=(.56, .062),
                       handlelength=2.05, handletextpad=.48, **key)
        axes[1].legend(handles=[data[0], data[2], data[1], data[3]], loc="upper left",
                       bbox_to_anchor=(.04, .94),
                       handlelength=1.0, handletextpad=.31, **key)
    return fig, access


def check_review(fig):
    """Check the exact 161 dpi preview in the author's review environment."""
    import hashlib
    import io
    from scripts.plotting.plot_style import figure_style_context

    buffer = io.BytesIO()
    with figure_style_context(fig):
        fig.savefig(buffer, format="png", dpi=161)
    digest = hashlib.sha256(buffer.getvalue()).hexdigest()
    base.require(digest == REVIEW_SHA, f"reviewed B_window PNG not reproduced: {digest}")
    return digest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT, help="New single-figure directory.")
    parser.add_argument("--check-review", action="store_true",
                        help="Only reproduce the reviewed proof in memory in the review environment.")
    args = parser.parse_args()
    if not args.check_review and args.out.exists():
        raise FileExistsError(args.out)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    model, measurements, inputs = load_inputs()
    profile = load_profile("strict_aps_v2")
    fig, access = render(model, measurements, profile)
    try:
        if args.check_review:
            print(check_review(fig))
            return
        print(deliver_figure(fig, args.out, profile, figure_id="kpi_charge_pair_freezeout",
                             prescription_id=base.ROUTE, direct_inputs=inputs, accessibility=access))
    finally:
        plt.close(fig)


if __name__ == "__main__":
    main()
