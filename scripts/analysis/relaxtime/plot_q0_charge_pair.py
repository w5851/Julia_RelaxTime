"""Paired charged K/pi comparison on the frozen q=0 reference grid.

Plot saved diagnostics only: no solver, interpolator, fit, gap filling or
acceptance correction. See --help and the adjacent analysis record.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.analysis.relaxtime.plot_freezeout_comparison import CURVE_STYLES, PROFILE_LABELS
from scripts.plotting.plot_accessibility import accessibility_record
from scripts.plotting.plot_manifest import sha256_file
from scripts.plotting.plot_meta import deliver_figure, direct_input_records
from scripts.plotting.plot_style import configure_axis_ticks, figure_size_inches, load_profile, style_context

CASE = "q0_charge_pair_20261214_v1"
EXPT = ROOT / "data/inputs" / f"meson_freezeout_experiment_{CASE}"
REGISTER = EXPT / "sources.json"
RESULTS = ROOT / "data/outputs/results/relaxtime/meson_density"
FROZEN = RESULTS / "freezeout_defaults_20261017_fine/freezeout_ratios.csv"
FROZEN_SHA = "d309b78c23d01bb2974c5539a1ce558de995bc4a7cdbf385c5922021e00be225"
FIGURE = ROOT / "data/outputs/figures/relaxtime/meson_density" / CASE
EXPERIMENTAL_TABLE = EXPT / "experimental_ratios.csv"
ROUTE = "q0_lambda_reference"
PROFILES = ("cleymans2006", "andronic2018")
ENERGY = "sqrt_s_NN_GeV"
RATIOS = {"plus": "Kplus_over_pi_plus", "minus": "Kminus_over_pi_minus"}
SETTINGS = dict(endpoint_policy="finite_window", qmax=8.0, tail_nodes=96, mesh=256,
                q_nodes=32, omega_nodes=128, omega_lower_inv_fm=1e-5, cut_nodes=96)


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        require(reader.fieldnames and len(set(reader.fieldnames)) == len(reader.fieldnames),
                f"missing or duplicate CSV fields: {path}")
        return list(reader)


def source_file(entry):
    path = ROOT / entry["path"]
    require(sha256_file(path) == entry["sha256"], f"source changed: {path}")
    return path


def error_bars(entry):
    """Keep published combined errors, otherwise combine stat/sys per side."""
    errors = entry["errors"]
    labels = [e.get("label", "combined").strip(".") for e in errors]
    require(labels in (["combined"], ["stat", "sys"], ["stat", "syst"]),
            f"unrecognized error convention: {labels}")

    def component(e, side):
        if "symerror" in e:
            return float(e["symerror"])
        return float(e["asymerror"][side]) * (-1 if side == "minus" else 1)

    widths = []
    for side in ("minus", "plus"):
        terms = [component(e, side) for e in errors]
        require(all(math.isfinite(t) and t >= 0 for t in terms), "invalid error component")
        widths.append(math.hypot(*terms))
    return widths


def paired_experiments():
    """Replay source extraction. The positive edition fixes exact observation IDs."""
    register = json.loads(REGISTER.read_text(encoding="utf-8"))
    candidates = read_rows(source_file(register["positive_index"]))
    ref = {(r["source"], float(r[ENERGY])): r for r in candidates}
    require(len(ref) == len(candidates) == 39, "unexpected positive edition")
    rows = []

    def add(src, energy, plus, minus):
        old = ref[src["doi"], energy]
        acceptance = "4pi" if "full phase space" in old["rapidity"] else "midrapidity"
        require(old["charge"] == "K+/pi+" and old["method"].startswith("published")
                and src["acceptance"] == acceptance, f"unmatched acceptance: {old['id']}")
        row = {"id": old["id"], ENERGY: energy, "source": src["doi"],
               "experiment": old["experiment"], "system": old["system"],
               "centrality": old["centrality"], "rapidity": old["rapidity"],
               "acceptance": acceptance}
        for sign, entry in (("plus", plus), ("minus", minus)):
            ratio = float(entry["value"])
            down, up = error_bars(entry)
            require(math.isfinite(ratio) and ratio > 0, f"invalid {sign} ratio: {old['id']}")
            row.update({RATIOS[sign]: ratio, f"{sign}_error_low": down,
                        f"{sign}_error_high": up, f"{sign}_group": entry["group"],
                        f"{sign}_components": json.dumps(entry["errors"], separators=(",", ":"))})
            if sign == "plus":
                for key, actual in zip(("ratio", "error_minus", "error_plus"), (ratio, down, up)):
                    require(math.isclose(actual, float(old[key]), abs_tol=1e-15, rel_tol=1e-13),
                            f"positive comparison changed: {old['id']} {key}")
        rows.append(row)

    for src in register["hepdata"]:
        table = json.loads(source_file(src).read_text(encoding="utf-8"))
        require(table["doi"] == src["doi"], "HEPData DOI mismatch")
        start = len(rows)
        for point in table["values"]:
            energy = float(point["x"][0]["value"])
            if (src["doi"], energy) not in ref:
                continue  # Older RHIC compilation is not in this reference edition.
            groups = {e["group"]: e for e in point["y"]}
            require(len(groups) == len(point["y"]) == 2, "HEPData charge column mismatch")
            plus, minus = (groups[src[f"{sign}_group"]] for sign in RATIOS)
            if minus["value"] == "-":
                require(energy == 2.35, "unexpected missing charge")
                continue
            add(src, energy, plus, minus)
        require(len(rows) - start == src["count"], f"support changed: {src['doi']}")

    ix = register["star2009"]
    source_file(ix)  # The frozen Table IX crop binds the manual transcription.
    for record in ix["rows"]:
        energy = record["energy"]
        require(ref[ix["doi"], energy]["centrality"] == record["centrality"],
                f"STAR Table IX centrality mismatch at {energy}")
        columns = [{"value": record[s][0], "errors": [{"symerror": record[s][1]}],
                    "group": "Table IX: " + s} for s in RATIOS]
        add(ix, energy, *columns)
    require(len(rows) == len({r["id"] for r in rows}) == 28, "unpaired or duplicate observation")
    require(sum(r["acceptance"] == "4pi" for r in rows) == 10, "unexpected acceptance counts")
    return sorted(rows, key=lambda r: (r[ENERGY], r["id"]))


def experiment_bytes(rows):
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8")


def prepare_experiment(path):
    """Write once. Never update either the source or an earlier derived file."""
    data = experiment_bytes(paired_experiments())
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("xb") as stream:
        stream.write(data)
    return path



def boolean(value):
    require(value in ("true", "false"), f"invalid CSV boolean: {value}")
    return value == "true"


def index_rows(rows):
    entries = {(row["profile_name"], float(row[ENERGY])): row for row in rows}
    require(len(entries) == len(rows), "duplicate model profile/energy")
    return entries


def checked_json(path):
    digest = path.with_name(path.name + ".sha256").read_text(encoding="utf-8").strip()
    require(digest == sha256_file(path), f"checksum mismatch: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def validate_run(run, manifest, frozen):
    """Pin the reference prescription, resolution and background, not just the filename."""
    for record, role in ((run, "run"), (manifest, "manifest")):
        require(record["schema"] == f"q0_charge_pair_{role}_v1", f"wrong {role} schema")
        require(record["density_route"] == record["prescription_id"] == ROUTE
                and record["endpoint_policy"] == "finite_window", f"foreign prescription in {role}")
        require(record["resolution"] == "fine" and record["settings"] == SETTINGS,
                f"wrong resolution in {role}")
        require(record["production_authorized"] is False and record["diagnostic_only"] is True,
                f"diagnostic scope changed: {role}")
        require(record["full_grid"] is True and record["point_count"] == 100
                and sorted(record["profiles"]) == sorted(PROFILES), f"incomplete {role}")
    require(manifest["scan_identity"] == run["scan_identity"]
            and run["original_scan_identity"] == frozen["scan_identity"], "scan identity mismatch")
    for name in ("points", "settings", "coordinate_contract", "background_contract",
                 "config", "parameter_policy"):
        require(run[name] == frozen[name], f"frozen {name} changed")
    require(manifest["positive_regression_passed"] is True, "positive regression not passed")


def validate_rows(rows, reference):
    """Reconcile support, physical masks and all finite ratio/density pairs."""
    data = index_rows(rows)
    old = index_rows(reference)
    require(len(old) == 100 and data.keys() == old.keys(), "not the frozen energy grid")
    for key, row in data.items():
        previous = old[key]
        require(row["density_route"] == ROUTE and row["endpoint_policy"] == "finite_window"
                and boolean(row["diagnostic_only"]) and not boolean(row["production_authorized"]),
                f"unexpected prescription at {key}")
        for field in ("family", "source_tag"):
            require(row[field] == previous[field], f"{field} differs at {key}")
        for field in ("T_MeV", "muB_MeV", "background_residual"):
            require(float(row[field]) == float(previous[field]), f"{field} differs at {key}")
        require(all(math.isfinite(float(row[k])) for k in ("muQ_MeV", "muS_MeV")),
                f"missing chemical potential at {key}")
        require(row["plus_passed"] == previous["plus_passed"] == row["original_plus_passed"]
                and boolean(row["positive_regression_passed"]), f"positive regression flag at {key}")
        for sp in ("pi", "K"):
            field = f"{sp}_plus_endpoint_warning_shells"
            require(int(row[field]) == int(previous[field]), f"{field} differs at {key}")
        for field in (RATIOS["plus"], "pi_plus_density_inv_fm3", "K_plus_density_inv_fm3"):
            a, b = float(row[field]), float(previous[field])
            require((math.isnan(a) and math.isnan(b)) or math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-12),
                    f"positive regression: {field} at {key}")
        for sign, field in RATIOS.items():
            passed = boolean(row[f"{sign}_passed"])
            require(row[f"{sign}_status"] == ("screened" if passed else "gate_failed"),
                    f"inconsistent {sign} status at {key}")
            ratio = float(row[field])
            for species in ("pi", "K"):
                count = int(row[f"{species}_{sign}_endpoint_warning_shells"])
                require(0 <= count <= SETTINGS["q_nodes"], f"bad warning count at {key}")
            if not passed:
                require(math.isnan(ratio), f"failed {sign} point must be NaN at {key}")
                require(any(row[f"{sp}_{sign}_failure_reason"].strip() for sp in ("pi", "K")),
                        f"missing {sign} failure explanation at {key}")
                continue
            pion = float(row[f"pi_{sign}_density_inv_fm3"])
            kaon = float(row[f"K_{sign}_density_inv_fm3"])
            require(all(math.isfinite(v) and v > 0 for v in (ratio, pion, kaon)),
                    f"nonpositive or nonfinite {sign} support at {key}")
            require(math.isclose(ratio * pion, kaon, rel_tol=1e-12), f"ratio/density mismatch at {key}")
        require(boolean(row["paired_passed"]) == all(boolean(row[f"{s}_passed"]) for s in RATIOS),
                f"paired mask mismatch at {key}")
    return [data[key] for key in sorted(data)]


def load_model(directory):
    require(sha256_file(FROZEN) == FROZEN_SHA, "changed frozen positive control")
    original = checked_json(FROZEN.with_name("run.json"))
    require(original["scan_identity"] == "dea79282e3dcfeb63634801bcb58b65691e0946ceb127326c8b9bb2a3d4b5544",
            "wrong reference scan")
    run = checked_json(directory / "run.json")
    manifest = checked_json(directory / "manifest.json")
    validate_run(run, manifest, original)
    archive = checked_json(FROZEN.with_name("manifest.json"))
    pins = run["original_inputs"]
    require(pins["manifest"] == sha256_file(FROZEN.with_name("manifest.json"))
            and pins["run"] == archive["run_sha256"] == sha256_file(FROZEN.with_name("run.json"))
            and pins["csv"] == FROZEN_SHA, "unbound frozen source")
    background = {
        (p["profile_name"], p["point"][ENERGY]): f"points/{p['profile_name']}/energy_{p['energy_index']:03d}.json"
        for p in original["points"]
    }
    require(manifest["run_file"] == "run.json" and
            manifest["run_sha256"] == sha256_file(directory / "run.json"), "unbound run")
    table = directory / "freezeout_ratios.csv"
    outputs = manifest["outputs"]
    require(outputs[table.name] == sha256_file(table), "model table checksum mismatch")
    rows = validate_rows(read_rows(table), read_rows(FROZEN))
    for name in ("plus", "minus", "paired"):
        count = sum(boolean(r[f"{name}_passed"]) for r in rows)
        require(count == manifest[f"{name}_successful_points"], f"{name} count mismatch")
    linked = set()
    for row in rows:
        key = row["point_path"].replace("\\", "/")
        path = directory / key
        expected = background[row["profile_name"], float(row[ENERGY])]
        require(key == expected and row["background_source_sha256"] == archive["outputs"][expected],
                f"wrong frozen background: {key}")
        require(path.resolve().is_relative_to(directory.resolve()) and
                key.startswith(f"points/{row['profile_name']}/") and key.endswith(".json")
                and key not in linked, f"bad point link: {key}")
        linked.add(key)
        require(sha256_file(path) == outputs[key], f"point hash mismatch: {key}")
    return rows



# Keep the original figure family's system shapes, colors, and solid/dashed
# freezeout identities. Hollow markers are larger so coincident mid-y and
# full-phase-space measurements remain visible without shifting the energy.
XLIM = (2.05, 6400)
YLIM = (-.025, .46)
# System, acceptance, marker, color, size in points, drawing order.
# At 7.62 and 7.7 GeV the negative ratios nearly coincide. The smaller
# Au+Au disc is drawn last so that the corners of the Pb+Pb square show.
SYMBOLS = (("Au+Au", "midrapidity", "o", "#B2282E", 4.3, 6),
           ("Au+Au", "4pi", "o", "#B2282E", 6.8, 4),
           ("Pb+Pb", "midrapidity", "s", "#222222", 5.0, 5),
           ("Pb+Pb", "4pi", "s", "#222222", 6.8, 4))


def check_extent(model, observations):
    """Abort if the publication frame would conceal a datum or uncertainty."""
    for row in [*model, *observations]:
        require(XLIM[0] < float(row[ENERGY]) < XLIM[1], f"energy outside display: {row}")
    for sign, ratio in RATIOS.items():
        for row in model:
            if boolean(row[f"{sign}_passed"]):
                require(YLIM[0] < float(row[ratio]) < YLIM[1], f"model outside display: {row}")
        for row in observations:
            y = float(row[ratio])
            require(YLIM[0] < y - float(row[f"{sign}_error_low"]) <= y
                    <= y + float(row[f"{sign}_error_high"]) < YLIM[1],
                    f"experimental errors outside display: {row['id']}")


def render(model, observations, profile):
    """Both panels use the same coordinates. Never filter out a failed x."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import FixedLocator, FuncFormatter

    check_extent(model, observations)
    styles = CURVE_STYLES.select(PROFILES)
    encodings = [dict(value=s.series_id, color=s.color, noncolor_encoding=s.linestyle)
                 for s in styles]
    handles = [Line2D([], [], **s.plot_kwargs(), lw=1.6, label=PROFILE_LABELS[s.series_id])
               for s in styles]
    groups = []
    for system, acceptance, shape, color, marker_size, order in SYMBOLS:
        filled = acceptance == "midrapidity"
        label = f"{system}, " + ("mid-y" if filled else r"$4\pi$")
        style = dict(marker=shape, color=color, markersize=marker_size,
                     markeredgewidth=.85, markerfacecolor=color if filled else "none",
                     linestyle="none")
        handles.append(Line2D([], [], **style, label=label))
        encodings.append(dict(value=label, color=color,
                              noncolor_encoding=f"{shape}-{acceptance}"))
        selected = [r for r in observations if (r["system"], r["acceptance"]) == (system, acceptance)]
        groups.append((selected, style, order))
    require(sum(len(g[0]) for g in groups) == len(observations), "unmapped experimental points")
    access = accessibility_record(encodings, backgrounds=["#FFFFFF"],
                                  background_scope="white axes; no shaded areas")
    size = figure_size_inches(profile, "double_column")
    with style_context(profile) as context:
        fig, axes = plt.subplots(nrows=2, sharex=True, sharey=True, figsize=size)
        context.bind(fig)
        fig.subplots_adjust(left=.124, right=.98, bottom=.153, top=.837, hspace=.105)
        fig.legend(handles=handles, loc="upper center", ncols=3, bbox_to_anchor=(.53, .997),
                   handlelength=2.15, columnspacing=1.45, handletextpad=.52,
                   labelspacing=.28, frameon=False, borderaxespad=.20)
        for ax, (sign, ratio), panel, charge in zip(axes, RATIOS.items(), ("a", "b"), ("+", "-")):
            for style in styles:
                points = sorted((r for r in model if r["profile_name"] == style.series_id),
                                key=lambda r: float(r[ENERGY]))
                ax.plot([float(r[ENERGY]) for r in points],
                        [float(r[ratio]) if boolean(r[f"{sign}_passed"]) else math.nan for r in points],
                        **style.plot_kwargs(), lw=1.6, zorder=2)
            for group, style, order in groups:
                x = [float(r[ENERGY]) for r in group]
                y = [float(r[ratio]) for r in group]
                errors = [[float(r[f"{sign}_error_{side}"]) for r in group]
                          for side in ("low", "high")]
                ax.errorbar(x, y, yerr=errors, **style, elinewidth=.70,
                            capsize=1.9, capthick=.70, zorder=order)
            ax.set_xscale("log")
            ax.set_xlim(*XLIM)
            ax.set_ylim(*YLIM)
            ax.xaxis.set_major_locator(FixedLocator([3, 10, 30, 100, 300, 1000, 3000]))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
            ax.yaxis.set_major_locator(FixedLocator([0., .1, .2, .3, .4]))
            ax.set_ylabel(rf"$K^{charge}/\pi^{charge}$", labelpad=5)
            ax.text(.977, .925, f"({panel})", transform=ax.transAxes, va="top", ha="right")
            configure_axis_ticks(ax, profile)
        axes[-1].set_xlabel(r"$\sqrt{s_{NN}}\;(\mathrm{GeV})$", fontsize=14, labelpad=3)
    return fig, access


def make_figure(directory, experiment, out):
    """Verify inputs and export one immutable figure bundle in a new directory."""
    import matplotlib.pyplot as plt

    if out.exists():
        raise FileExistsError(out)
    # sources.json is both a locator and the direct STAR Table IX transcription.
    # Individual point files and the Table IX crop are integrity-checked, not
    # data streams for the plot. Their hashes are in the two source registers.
    register = json.loads(REGISTER.read_text(encoding="utf-8"))
    inputs = direct_input_records([
        directory / "freezeout_ratios.csv", directory / "manifest.json", directory / "run.json",
        FROZEN, FROZEN.with_name("run.json"), FROZEN.with_name("manifest.json"), experiment, REGISTER,
        ROOT / register["positive_index"]["path"],
        *(ROOT / source["path"] for source in register["hepdata"]),
    ])
    model = load_model(directory)
    require(experiment.read_bytes() == experiment_bytes(paired_experiments()),
            "experimental table does not match the paired source extraction")
    observations = read_rows(experiment)
    profile = load_profile("strict_aps_v2")
    fig, access = render(model, observations, profile)
    try:
        return deliver_figure(fig, out, profile, figure_id="kpi_charge_pair_freezeout",
                              prescription_id=ROUTE, direct_inputs=inputs, accessibility=access)
    finally:
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=RESULTS / CASE,
                        help="Saved full-grid charge-pair results (no solver is run).")
    parser.add_argument("--experiment", type=Path, default=EXPERIMENTAL_TABLE,
                        help="Paired CSV to verify and plot, or a NEW file in preparation mode.")
    parser.add_argument("--prepare-experiments", action="store_true",
                        help="Only extract the paired CSV from the frozen sources; never overwrite.")
    parser.add_argument("--out", type=Path, default=FIGURE, help="New single-figure directory.")
    args = parser.parse_args()
    if args.prepare_experiments:
        print(prepare_experiment(args.experiment))
        return

    import matplotlib
    matplotlib.use("Agg")
    print(make_figure(args.run_dir, args.experiment, args.out))


if __name__ == "__main__":
    main()
