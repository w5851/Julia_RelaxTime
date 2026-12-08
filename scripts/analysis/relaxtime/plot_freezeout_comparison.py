"""Plot frozen q0 chemical-freezeout calculations and published experiments.

No solver calls, interpolation, parameter adjustment, or replacement of failures.
The primary comparison uses equal weight per published Au+Au energy, not per
theoretical support point. Charge-summed ALICE and digitized HADES stay auxiliary.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import shutil
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.plotting.plot_manifest import (
    build_manifest, generator_record, input_record, output_record,
    runtime_record, sha256_file, write_manifest,
)
from scripts.plotting.plot_quality import export_figure, inspect_export, placement_limits
from scripts.plotting.plot_style import load_profile, style_context, configure_axis_ticks, figure_size_inches
from scripts.plotting.plot_series import SeriesStyle, SeriesStyleRegistry
from scripts.plotting.plot_accessibility import accessibility_record
from scripts.plotting.validate_plot_artifact import validate_manifest

PROFILE_LABELS = {"cleymans2006": "Cleymans (2006)", "andronic2018": "Andronic (2018)"}
CURVE_STYLES = SeriesStyleRegistry("freezeout_defaults_v1", (
    SeriesStyle("cleymans2006", "#0072B2", "-"),
    SeriesStyle("andronic2018", "#D55E00", "--"),
))


def truth(value):
    return str(value).lower() == "true"


def checked_json(path):
    checksum = path.with_name(path.name + ".sha256")
    if checksum.read_text(encoding="utf-8").strip() != sha256_file(path):
        raise ValueError(f"checkpoint checksum mismatch: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def load_calculation(run_dir, *, plot_only=False):
    manifest = checked_json(run_dir / "manifest.json")
    state = checked_json(run_dir / "run.json")
    if manifest["scan_identity"] != state["scan_identity"] or manifest["run_sha256"] != sha256_file(run_dir / "run.json"):
        raise ValueError("calculation run and manifest identities disagree")
    if manifest["density_route"] != "q0_lambda_reference":
        raise ValueError("this comparison requires the q0 reference route")
    outputs = manifest["outputs"]
    if plot_only:
        outputs = {"freezeout_ratios.csv": outputs["freezeout_ratios.csv"]}
    for path, digest in outputs.items():
        if sha256_file(run_dir / path) != digest:
            raise ValueError(f"frozen calculation changed: {path}")
    with (run_dir / "freezeout_ratios.csv").open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    result = {}
    for row in rows:
        profile = row["profile_name"]
        energy = float(row["sqrt_s_NN_GeV"])
        if energy in result.setdefault(profile, {}):
            raise ValueError(f"duplicate energy for {profile}: {energy}")
        passed = truth(row["plus_passed"])
        value = float(row["Kplus_over_pi_plus"] or "nan")
        if passed and not math.isfinite(value):
            raise ValueError("passed calculation has nonfinite ratio")
        if not passed and math.isfinite(value):
            raise ValueError("failed calculation must not supply a plotting value")
        result[profile][energy] = {**row, "energy": energy, "ratio": value, "passed": passed,
            "T_MeV": float(row["T_MeV"]), "muB_MeV": float(row["muB_MeV"])}
    if len(rows) != manifest["point_count"]:
        raise ValueError("calculation point count mismatch")
    return result, manifest, state


def load_experiment(path):
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if len({r["id"] for r in rows}) != len(rows):
        raise ValueError("duplicate experimental observation")
    return [{**r, "energy": float(r["sqrt_s_NN_GeV"]), "ratio": float(r["ratio"]),
        "error_minus": float(r["error_minus"]), "error_plus": float(r["error_plus"]),
        "primary_auau": truth(r["primary_auau"]), "auxiliary_horn": truth(r["auxiliary_horn"])} for r in rows]


def experiment_provenance(path):
    """Use the input edition's existing source record."""
    directory = Path(path).parent
    source = directory / "sources.json"
    if not source.is_file():
        source = directory / "README.md"
    return input_record(source, role="experimental_provenance")


def experiment_groups(experiments, *, na49_filled=True):
    """Keep experiment, charge and acceptance identities distinct in both plots."""
    def full_phase_space(row):
        return "full phase space" in row["rapidity"]

    definitions = [
        ("AuAu", lambda r: r["experiment"] in {"AGS", "STAR"} and not full_phase_space(r),
            "o", "#B2282E", "Au+Au: AGS, STAR", True, "experimental"),
        ("NA49", lambda r: r["experiment"] == "NA49" and not full_phase_space(r),
            "s", "#222222", "Pb+Pb: NA49", True, "experimental"),
        ("AuAu4pi", lambda r: r["system"] == "Au+Au" and full_phase_space(r),
            "o", "#B2282E", r"Au+Au: AGS, BRAHMS ($4\pi$)", False, "experimental"),
        ("NA494pi", lambda r: r["experiment"] == "NA49" and full_phase_space(r),
            "s", "#222222", r"Pb+Pb: NA49 ($4\pi$)", False, "experimental"),
        ("BRAHMS", lambda r: r["experiment"] == "BRAHMS" and not full_phase_space(r),
            "P", "#6A3D9A", "Au+Au: BRAHMS (y=0)", True, "experimental"),
        ("STARBESII", lambda r: r["experiment"] == "STAR BES-II",
            "^", "#6A3D9A", "Au+Au: BES-II (derived, prelim.)", False, "digitized_reference"),
        ("ALICE", lambda r: r["experiment"] == "ALICE",
            "v", "#222222", "Pb+Pb: ALICE (charge sum)", False, "experimental"),
        ("HADES", lambda r: r["experiment"] == "HADES",
            "+", "#B2282E", "Au+Au: HADES (digitized)", True, "digitized_reference"),
        ("NA61", lambda r: r["experiment"] == "NA61/SHINE",
            "D", "#006D2C", r"Pb+Pb: NA61/SHINE ($4\pi$, prelim.)", False, "digitized_reference"),
    ]
    groups = []
    for name, select, marker, color, label, filled, state in definitions:
        rows = [r for r in experiments if select(r)]
        if rows:
            groups.append(dict(name=name, rows=rows, marker=marker, color=color,
                label=label, filled=filled, state=state))
    return groups


def experimental_caption():
    return (
        "Filled red circles and black squares denote AGS/STAR Au+Au and NA49 Pb+Pb midrapidity ratios. "
        "Open red circles and black squares denote the full-phase-space AGS/BRAHMS and NA49 energy scan. "
        "The purple filled cross is BRAHMS at 62.4 GeV and y=0 (0-10% centrality). "
        "Purple open triangles are three STAR BES-II preliminary ratios derived from Fig. 1 of "
        "EPJ Web Conf. 296, 14009 (2024): midrapidity pi+ and K+ yields, with the K+ plotting factor 2.5 removed. "
        "Their bars propagate the plotted combined yield errors assuming zero kaon-pion covariance; "
        "they are derived uncertainties, distinct from the graphical reading interval. "
        "The open green diamond is NA61/SHINE preliminary Pb+Pb at 7.62 GeV, 0-7.2% centrality and 4pi acceptance, "
        "read from the source vector figure with statistical and systematic errors combined in quadrature. "
        "The added reference observations do not enter the frozen parameter scores. "
    )


def prepare_review_directories(output, results, *, replace_draft=False):
    """An explicit replacement rewrites draft outputs without deleting directories."""
    if results == output or results.is_relative_to(output) or output.is_relative_to(results):
        raise ValueError("figure and result directories must be separate case directories")
    if output.exists() or results.exists():
        if not replace_draft:
            raise FileExistsError(f"plot case exists: {output}; use --replace-draft for an unaccepted PNG draft")
        manifest_path = output / "plot_manifest.json"
        existing = json.loads(manifest_path.read_text(encoding="utf-8"))
        if (existing.get("delivery_stage") != "png_review"
                or existing.get("validation", {}).get("author_review") != "pending"):
            raise ValueError("only an unaccepted PNG draft can be replaced")
    output.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)


def export_review_png(figure, stem, profile):
    """Render with the shared quality checks before writing the approved draft."""
    with tempfile.TemporaryDirectory(prefix="freezeout-png-") as temporary:
        outputs, quality = export_figure(figure, Path(temporary) / stem.name, profile, formats=["png"])
        target = stem.with_suffix(".png")
        shutil.copyfile(Path(temporary) / target.name, target)
        record = output_record(target, fmt="png", dpi=profile.dpi, vector=False)
        record["inspection"] = outputs[0]["inspection"]
    return [record], quality


def write_review_manifest(path, manifest):
    with tempfile.TemporaryDirectory(prefix="freezeout-manifest-") as temporary:
        staged = Path(temporary) / "plot_manifest.json"
        write_manifest(staged, manifest)
        shutil.copyfile(staged, path)


def residual_summary(pairs):
    residuals = [p[0] - p[1] for p in pairs]
    if not residuals:
        return {"count": 0, "rmse": None, "mae": None, "mean_signed_bias": None}
    return {"count": len(residuals), "rmse": math.sqrt(sum(x*x for x in residuals)/len(residuals)),
        "mae": sum(abs(x) for x in residuals)/len(residuals),
        "mean_signed_bias": sum(residuals)/len(residuals)}


def compare(models, experiments):
    profiles = list(models)
    if len(profiles) < 2:
        raise ValueError("at least two profiles are required for comparison")
    requested = [r for r in experiments if r["primary_auau"] or r["auxiliary_horn"]]
    common = []
    excluded = []
    for observation in requested:
        energy = observation["energy"]
        if any(energy not in models[p] for p in profiles):
            raise ValueError(f"calculate the experimental energy directly; no interpolation: {energy}")
        if all(models[p][energy]["passed"] for p in profiles):
            common.append(observation)
        else:
            excluded.append({"id": observation["id"], "energy": energy,
                "failed_profiles": [p for p in profiles if not models[p][energy]["passed"]]})
    primary = [r for r in common if r["primary_auau"]]
    if not primary:
        raise ValueError("no common valid Au+Au comparisons")
    summaries = {}
    residual_rows = []
    for profile, points in models.items():
        def score(predicate):
            return residual_summary([(points[r["energy"]]["ratio"], r["ratio"]) for r in common if predicate(r)])
        window = sorted((p for p in points.values() if p["passed"] and 4 <= p["energy"] <= 20), key=lambda p: p["energy"])
        if not window:
            raise ValueError(f"no valid horn-window support for {profile}")
        index = max(range(len(window)), key=lambda i: window[i]["ratio"])
        peak = window[index]
        bracket = [window[max(0,index-1)]["energy"], window[min(len(window)-1,index+1)]["energy"]]
        at = lambda energy: points[energy]["ratio"] if energy in points and points[energy]["passed"] else None
        summaries[profile] = {
            "AuAu_primary": score(lambda r: r["primary_auau"]),
            "AuAu_horn_4_to_20_GeV": score(lambda r: r["primary_auau"] and 4 <= r["energy"] <= 20),
            "AuAu_19p6_to_200_GeV": score(lambda r: r["primary_auau"] and r["energy"] >= 19.6),
            "NA49_auxiliary": score(lambda r: r["auxiliary_horn"]),
            "sampled_peak_4_to_20_GeV": {"energy_GeV": peak["energy"], "ratio": peak["ratio"],
                "neighbor_bracket_GeV": bracket, "at_window_edge": index in (0,len(window)-1),
                "interpretation": "maximum of directly evaluated support; not a fitted continuous peak"},
            "ratio_at_7p7": at(7.7), "ratio_at_200": at(200.),
            "NA49_7p62_minus_17p27": None if at(7.62) is None or at(17.27) is None else at(7.62)-at(17.27),
            "negative_passed_points": sum(p["passed"] and p["ratio"] < 0 for p in points.values()),
        }
        for r in common:
            point = points[r["energy"]]
            residual_rows.append({"profile_name": profile, "experiment_id": r["id"], "system": r["system"],
                "sqrt_s_NN_GeV": r["energy"], "T_MeV": point["T_MeV"], "muB_MeV": point["muB_MeV"],
                "model_ratio": point["ratio"], "experimental_ratio": r["ratio"],
                "residual": point["ratio"]-r["ratio"], "primary_auau": r["primary_auau"]})
    best = min(profiles, key=lambda p: summaries[p]["AuAu_primary"]["rmse"])
    metric = {"schema": "chemical_freezeout_default_comparison_v1", "primary_metric": "equal-weight AuAu RMSE",
        "selection_scope": "descriptive comparison/model selection on these observations; not independent validation or a fit",
        "parameter_adjustment": False, "common_primary_points": len(primary), "excluded_failed_observations": excluded,
        "best_default_on_primary_metric": best, "profiles": summaries,
        "experimental_features": {"STAR_7p7": next(r["ratio"] for r in experiments if r["id"] == "STAR_BES_7.7"),
            "STAR_200": next(r["ratio"] for r in experiments if r["id"] == "STAR_200"),
            "NA49_7p62_minus_17p27": next(r["ratio"] for r in experiments if r["id"] == "NA49_7.62")-
                next(r["ratio"] for r in experiments if r["id"] == "NA49_17.27")}}
    return metric, residual_rows


def compare_resolutions(refined, reference):
    """Compare only identical thermodynamic coordinates; retain failure changes."""
    if set(refined) != set(reference):
        raise ValueError("resolution comparison requires the same profile names")
    profiles = {}
    for name, points in refined.items():
        old = reference[name]
        if not set(old).issubset(points):
            raise ValueError(f"refined run is missing reference energies for {name}")
        differences, failures = [], []
        for energy in sorted(old):
            a, b = points[energy], old[energy]
            if any(a[key] != b[key] for key in ("T_MeV", "muB_MeV")):
                raise ValueError(f"thermodynamic coordinates changed for {name} at {energy}")
            if not (a["passed"] and b["passed"]):
                failures.append({"energy_GeV":energy,"reference_passed":b["passed"],"refined_passed":a["passed"]})
                continue
            absolute = abs(a["ratio"]-b["ratio"])
            differences.append({"energy_GeV":energy,"absolute_ratio_difference":absolute,
                "relative_to_reference":absolute/abs(b["ratio"]) if b["ratio"] != 0 else None})
        relative = [d for d in differences if d["relative_to_reference"] is not None]
        profiles[name] = {
            "common_valid_points":len(differences),
            "added_refined_energies_GeV":sorted(set(points)-set(old)),
            "max_absolute_difference":max(differences,key=lambda d:d["absolute_ratio_difference"],default=None),
            "max_relative_difference":max(relative,key=lambda d:d["relative_to_reference"],default=None),
            "mean_absolute_difference":sum(d["absolute_ratio_difference"] for d in differences)/len(differences) if differences else None,
            "failure_comparison":failures,
        }
    return {"schema":"chemical_freezeout_resolution_comparison_v1",
        "method":"exact profile and energy match; no interpolation; absolute refined-minus-reference ratio difference",
        "profiles":profiles}


def render(models, experiments, output_dir, result_dir, calculation, state, run_dir, experiment_path,
           *, series_order=None, direct_inputs=None):
    import matplotlib.pyplot as plt

    profile = load_profile("candidate_aps_v2")
    profiles = list(dict.fromkeys(point["profile_name"] for point in state["points"])) if series_order is None else list(series_order)
    if not profiles or any(name not in models for name in profiles):
        raise ValueError("series_order must select existing calculation profiles")
    styles = CURVE_STYLES.select(profiles)
    with style_context(profile) as context:
        figure, ax = plt.subplots(figsize=(figure_size_inches(profile)[0], 6.0))
        context.bind(figure)
        try:
            return _render_figure(figure, ax, profile, context.font, profiles, styles, models, experiments,
                output_dir, result_dir, calculation, state, run_dir, experiment_path, direct_inputs)
        finally:
            plt.close(figure)


def _render_figure(figure, ax, profile, font, profiles, styles, models, experiments,
                   output_dir, result_dir, calculation, state, run_dir, experiment_path, direct_inputs):
    import matplotlib
    from matplotlib.ticker import FixedLocator, FuncFormatter, MultipleLocator
    from PIL import Image

    figure.subplots_adjust(left=.115, right=.975, bottom=.16, top=.96)
    encodings, series = [], []
    for name, style in zip(profiles, styles):
        points = sorted(models[name].values(), key=lambda p: p["energy"])
        ax.plot([p["energy"] for p in points], [p["ratio"] if p["passed"] else math.nan for p in points],
            **style.plot_kwargs(), linewidth=1.6, label=PROFILE_LABELS.get(name,name), zorder=2)
        encodings.append({"value": name, "color": style.color, "noncolor_encoding": style.linestyle})
        series.append({"series_id": name, "state": "q0_reference_diagnostic", "support_rule": "direct energy solves",
            "mask_rule": "failed=NaN; disconnect at every failed support point", "point_count": len(points),
            "failure_count": sum(not p["passed"] for p in points),
            "endpoint_warning_points": sum(int(p["pi_plus_endpoint_warning_shells"])+int(p["K_plus_endpoint_warning_shells"])>0 for p in points)})
    for group in experiment_groups(experiments):
        name, rows, marker, color, label, filled = (group[key] for key in
            ("name", "rows", "marker", "color", "label", "filled"))
        kwargs = dict(fmt=marker, color=color, markerfacecolor=color if filled else "white",
            markeredgecolor=color, markersize=6 if name == "NA61" else 5.2, markeredgewidth=.85, elinewidth=.65,
            capsize=2, capthick=.65, linestyle="none", label=label, zorder=4)
        errors = None if name == "HADES" else [[r["error_minus"] for r in rows], [r["error_plus"] for r in rows]]
        ax.errorbar([r["energy"] for r in rows], [r["ratio"] for r in rows], yerr=errors, **kwargs)
        encodings.append({"value":name,"color":color,"noncolor_encoding":f"{marker}; {'filled' if filled else 'open'}"})
        series.append({"series_id": name, "state": group["state"],
            "support_rule": "retained source observations; separate systems/charges/acceptances", "mask_rule": "none",
            "rapidity": sorted({r["rapidity"] for r in rows}),
            "error_methods": sorted({r["error_method"] for r in rows}),
            "point_count": len(rows), "ids": [r["id"] for r in rows]})
    valid_values = [p["ratio"] for points in models.values() for p in points.values() if p["passed"]]
    ax.set_xscale("log")
    ax.set_xlim(2.1, 7000.)
    # Empty space above the high-energy plateau carries the user-preferred
    # in-panel legend. No computed extrema are clipped to create this space.
    ax.set_ylim(min(0., min(valid_values)-.02), max(.88, math.ceil((max(valid_values)+.08)/.05)*.05))
    ax.xaxis.set_major_locator(FixedLocator([3, 10, 100, 1000]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x:g}"))
    ax.yaxis.set_major_locator(MultipleLocator(.1))
    configure_axis_ticks(ax, profile)
    xlabel, ylabel = r"$\sqrt{s_{NN}}\;(\mathrm{GeV})$", r"$K^+/\pi^+$"
    ax.set_xlabel(xlabel); ax.set_ylabel(ylabel, labelpad=8)
    ax.text(.025, .962, "PNJL + GBU\nChemical freezeout", transform=ax.transAxes,
        va="top", fontsize=12)
    legend_labels = ax.get_legend_handles_labels()[1]
    ax.legend(loc="upper right", fontsize=12, handlelength=2.3, labelspacing=.32,
        borderaxespad=.55, frameon=False)
    access = accessibility_record(encodings, backgrounds=["#FFFFFF"], background_scope="white axes; no fill")
    if direct_inputs is not None:
        from scripts.plotting.plot_meta import deliver_figure

        return deliver_figure(figure, output_dir, profile, figure_id="kplus_piplus_freezeout_defaults",
                              prescription_id=state.get("prescription_id") or state["git_head"],
                              direct_inputs=direct_inputs, accessibility=access)
    outputs, quality = export_review_png(figure, output_dir / "kplus_piplus_freezeout_defaults", profile)
    color_path = output_dir / "kplus_piplus_freezeout_defaults.png"
    gray_path = output_dir / "kplus_piplus_freezeout_defaults_gray.png"
    with Image.open(color_path) as im:
        im.convert("L").convert("RGB").save(gray_path, dpi=(profile.dpi,profile.dpi))
    gray = output_record(gray_path, fmt="png", dpi=profile.dpi, vector=False)
    gray["inspection"] = inspect_export(gray_path); outputs.append(gray)
    manifest = build_manifest(asset_id="meson_freezeout_defaults_20261017", figure_family="charged_meson_freezeout",
        case_slug=output_dir.name, figure_mode="audit", semantic_status="default_parameter_comparison",
        style_profile=profile.profile_id, publication_scope="internal_review",
        generator=generator_record(__file__, command=" ".join(sys.argv),
            runtime=runtime_record({"matplotlib": matplotlib.__version__})),
        inputs=[input_record(run_dir / "freezeout_ratios.csv", role="direct_q0_calculations", units={"T":"MeV","muB":"MeV","sqrt_s_NN":"GeV","density":"fm^-3","ratio":"dimensionless"}),
            input_record(run_dir / "run.json", role="calculation_identity"),
            input_record(run_dir / "manifest.json", role="calculation_manifest"),
            input_record(experiment_path, role="experimental_observations"),
            experiment_provenance(experiment_path),
            input_record(ROOT / "config/plotting/candidate_aps_v2.toml", role="plot_style_contract"),
            *[input_record(ROOT / "scripts/plotting" / name, role="shared_plotting_code") for name in
                ("plot_style.py", "plot_series.py", "plot_manifest.py", "plot_quality.py", "plot_accessibility.py", "validate_plot_artifact.py")]],
        axes=[{"field":"sqrt_s_NN_GeV","source_unit":"GeV","display_unit":"GeV","scale":"log","label":xlabel},
            {"field":"Kplus_over_pi_plus","source_unit":"dimensionless","display_unit":"dimensionless","scale":"linear","label":ylabel}],
        series=series, outputs=outputs, selection_rule="all directly calculated energies and the retained experimental table",
        interpolation_policy="none", connector_policy="forbidden",
        missing_value_policy="NaN breaks; no zero-fill, smoothing, or gap bridge",
        validation={"finite":True,"duplicate_keys":True,"support":True,
            "solver_called":False,"canonical_data_modified":False,"checks":"hashes, ratio finiteness, experiment energy coverage, measured rendering","author_review":"pending"},
        rendering={"delivery_stage":"png_review","vector_delivery_pending":True,"review_contract":"prd_review_v1",
            "figure_size_inches":list(figure.get_size_inches()),"size_override_reason":"Additional acceptance and preliminary-data groups need an in-panel legend above the high-energy plateau.","column":"double_column","font":font,
            "series_styles":CURVE_STYLES.record(profiles),
            "legend_policy":"declared_geometry_checked","legend_outside":False,
            "legend_placements":[{"legend_index":0,"host_axes_index":0,"title":"","labels":legend_labels,
                "placement":"in_axes","location":"upper right",
                "scope":"both chemical-freezeout curves and all experimental system/charge groups"}],
            "legend_layout_reason":"author preference for legends inside the same panel; geometry and curves checked",
            "color_route":"undecided_review","quality":quality,
            "placement_limits":placement_limits(quality,profile,outputs),
            "accessibility":access,
            "connections":"straight segments between adjacent valid direct support only",
            "HADES_error_display":"marker only; pixel uncertainty is not an experimental error bar"},
        calculation_sha=state["git_head"], source_run_id=calculation["scan_identity"])
    manifest.update({"delivery_stage":"png_review", "manuscript_eligible":False,
        "current_publication_layer":False,"vector_delivery_pending":True,
        "observable_note":"Local mesonic correlation densities compared with midrapidity and 4pi final yields. NA61 and derived BES-II references are preliminary; ALICE is a charge sum. Source acceptance and error definitions are retained.",
        "caption":input_record(result_dir / "caption.md",role="figure_caption"),
        "analysis_outputs":[input_record(result_dir/name,role="derived_comparison") for name in
            ("comparison_metrics.json","comparison_residuals.csv","resolution_comparison.json") if (result_dir/name).exists()]})
    write_review_manifest(output_dir / "plot_manifest.json", manifest)
    issues = validate_manifest(output_dir / "plot_manifest.json", repo_root=ROOT)
    if issues:
        raise ValueError("plot contract failed: " + "; ".join(issues))
    return manifest


def main():
    import matplotlib
    matplotlib.use("Agg")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--reference-run-dir", type=Path, help="optional lower-resolution run for matched numerical differences")
    parser.add_argument("--experiment", type=Path, default=ROOT / "data/inputs/meson_freezeout_experiment_20261017/experimental_ratios.csv")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--result-dir", type=Path,
        help="metrics and caption; defaults to the same case under results/relaxtime/meson_density")
    parser.add_argument("--replace-draft", action="store_true",
        help="replace the unaccepted PNG draft in place; no directories or unrelated files are deleted")
    parser.add_argument("--legacy-review", action="store_true", help="Produce historical PNG and comparison reports")
    args = parser.parse_args()
    output = args.output_dir.resolve()
    if not (args.legacy_review or args.result_dir or args.reference_run_dir or args.replace_draft):
        from scripts.plotting.plot_meta import direct_input_records

        run_dir, experiment = args.run_dir.resolve(), args.experiment.resolve()
        direct = direct_input_records([run_dir / "freezeout_ratios.csv", run_dir / "run.json", experiment])
        models, calculation, state = load_calculation(run_dir, plot_only=True)
        print(render(models, load_experiment(experiment), output, None, calculation, state,
                     run_dir, experiment, direct_inputs=direct))
        return
    result_dir = (args.result_dir or ROOT / "data/outputs/results/relaxtime/meson_density" / output.name).resolve()
    models, calculation, state = load_calculation(args.run_dir.resolve())
    experiments = load_experiment(args.experiment.resolve())
    metrics, residuals = compare(models, experiments)
    resolution_comparison = None
    if args.reference_run_dir:
        reference, reference_manifest, reference_state = load_calculation(args.reference_run_dir.resolve())
        for key in ("source_hashes", "config", "coordinate_contract", "background_contract", "density_route", "parameter_policy"):
            if state[key] != reference_state[key]:
                raise ValueError(f"resolution comparison changed calculation identity field: {key}")
        for key in ("qmax", "omega_lower_inv_fm", "endpoint_policy"):
            if state["settings"][key] != reference_state["settings"][key]:
                raise ValueError(f"resolution comparison changed integration support: {key}")
        resolution_comparison = compare_resolutions(models, reference)
        reference_metrics, _ = compare(reference, experiments)
        resolution_comparison.update({"reference_metrics":reference_metrics,"refined_metrics":metrics,
            "reference_settings":reference_state["settings"],"refined_settings":state["settings"],
            "reference_scan_identity":reference_manifest["scan_identity"],"refined_scan_identity":calculation["scan_identity"],
            "inputs":[input_record(args.reference_run_dir.resolve()/name,role="reference_resolution") for name in
                ("run.json","manifest.json","freezeout_ratios.csv")],
            "limitation":"sampling refinement only; fixed qmax and finite lower endpoint; not full production convergence"})
    prepare_review_directories(output, result_dir, replace_draft=args.replace_draft)
    (result_dir / "comparison_metrics.json").write_text(json.dumps(metrics,indent=2)+"\n",encoding="utf-8")
    if resolution_comparison is not None:
        (result_dir / "resolution_comparison.json").write_text(json.dumps(resolution_comparison,indent=2)+"\n",encoding="utf-8")
    with (result_dir / "comparison_residuals.csv").open("w",encoding="utf-8",newline="") as handle:
        writer = csv.DictWriter(handle,fieldnames=list(residuals[0])); writer.writeheader(); writer.writerows(residuals)
    (result_dir / "caption.md").write_text(
        "Charged kaon-to-pion ratio along two chemical-freezeout parameterizations. "
        "Solid blue: Cleymans et al. (2006); dashed orange: Andronic et al. (2018), "
        "both with their published central parameters. Curves show directly computed "
        "PNJL+GBU local density ratios with the q0_lambda_reference prescription, "
        "quark-only BQS constraints nS=0 and nQ/nB=0.4, xi=0, and a finite Bose "
        "window starting at 1e-5 fm^-1. Straight segments connect adjacent valid "
        "calculation points; failures remain gaps. These are diagnostic finite-window "
        "results, without a final-state decay or rapidity-acceptance model. "
        + experimental_caption() + "Open downward triangles: ALICE "
        "Pb+Pb charge-summed (K+ + K-)/(pi+ + pi-) ratios, used only as auxiliary "
        "high-energy observations. The red cross is a HADES point digitized from "
        "the supplied compilation; its pixel uncertainty is not an experimental "
        "error bar. Other bars combine available statistical and systematic "
        "uncertainties in quadrature; the STAR 14.5 GeV ratio is derived from "
        "published yields with zero-covariance error propagation. Source-specific "
        "centralities, rapidity windows and uncertainties are retained in the "
        "experimental input table. "
        f"Only the {metrics['common_primary_points']} common valid published Au+Au observations enter "
        "the primary equal-weight RMSE comparison. This PNG is for research review.\n",
        encoding="utf-8")
    render(models,experiments,output,result_dir,calculation,state,args.run_dir.resolve(),args.experiment.resolve())
    print(json.dumps({"figure":str(output / "kplus_piplus_freezeout_defaults.png"),
        "best_default":metrics["best_default_on_primary_metric"],"comparison_points":metrics["common_primary_points"]}))


if __name__ == "__main__":
    main()
