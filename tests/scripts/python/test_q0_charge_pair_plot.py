"""Charge-specific plotting controls; no solver or network access."""
from __future__ import annotations

import math
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.analysis.relaxtime import plot_q0_charge_pair as plot


def test_matched_charges_and_acceptances():
    rows = plot.paired_experiments()
    assert len(rows) == 28
    assert sum(r["acceptance"] == "midrapidity" for r in rows) == 18
    assert {r["system"] for r in rows} == {"Au+Au", "Pb+Pb"}
    assert min(r[plot.ENERGY] for r in rows) == 3.32
    assert max(r[plot.ENERGY] for r in rows) == 200
    table = {r["id"]: r for r in rows}
    star = table["STAR_BES_7.7"]
    assert (star["minus_group"], star["plus_group"]) == (0, 1)
    assert (star["Kminus_over_pi_minus"], star["Kplus_over_pi_plus"]) == (.077, .2227)
    assert table["STAR_54.4"]["Kminus_over_pi_minus"] == .13201
    assert table["STAR_54.4"]["minus_error_low"] == pytest.approx(math.hypot(.00008, .01424))
    na = table["NA49_7.62"]
    assert (na["minus_group"], na["plus_group"]) == (1, 0)
    assert na["plus_error_low"] == pytest.approx(math.hypot(.01, .021))
    assert na["plus_error_high"] == pytest.approx(math.hypot(.01, .016))
    for suffix in ("", "_4pi"):
        assert table["NA49_17.27" + suffix]["centrality"] == "0-5%"
    for name, value, error in [("STAR_62.4", .137, .010), ("STAR_130", .153, .010),
                               ("STAR_200", .151, .018)]:
        r = table[name]
        assert r["Kminus_over_pi_minus"] == value
        assert r["minus_error_low"] == r["minus_error_high"] == error
    assert table["STAR_130"]["centrality"] == "0-6%"


def test_extraction_is_byte_reproducible_and_never_overwrites(tmp_path):
    target = tmp_path / "expt.csv"
    plot.prepare_experiment(target)
    assert target.read_bytes() == plot.EXPERIMENTAL_TABLE.read_bytes()
    with pytest.raises(FileExistsError):
        plot.prepare_experiment(target)
    with pytest.raises(FileExistsError):
        plot.make_figure(tmp_path, target, tmp_path)
    assert target.read_bytes() == plot.EXPERIMENTAL_TABLE.read_bytes()


def test_refuse_hidden_error_bar():
    observations = plot.paired_experiments()
    observations[0]["minus_error_low"] = 1
    with pytest.raises(ValueError, match="experimental errors outside"):
        plot.check_extent([], observations)


@pytest.fixture(scope="module")
def results():
    directory = plot.RESULTS / plot.CASE
    if not (directory / "freezeout_ratios.csv").is_file():
        pytest.skip("saved charge-pair comparison unavailable")
    return directory


@pytest.fixture(scope="module")
def verified(results):
    rows = plot.read_rows(results / "freezeout_ratios.csv")
    return plot.validate_rows(rows, plot.read_rows(plot.FROZEN))


def test_reference_settings_and_full_point_chain(results):
    if not (results / "points").is_dir():
        pytest.skip("unpack the full charge-pair point bundle to verify point hashes")
    assert len(plot.load_model(results)) == 100
    run = plot.checked_json(results / "run.json")
    manifest = plot.checked_json(results / "manifest.json")
    baseline = plot.checked_json(plot.FROZEN.with_name("run.json"))
    for changes in ({"settings": dict(run["settings"], q_nodes=1)},
                    {"production_authorized": True}, {"density_route": "other"},
                    {"original_scan_identity": ""}, {"background_contract": {}}):
        with pytest.raises(ValueError):
            plot.validate_run(dict(run, **changes), manifest, baseline)


def test_model_masks_positive_regression_and_density_contract(verified):
    baseline = plot.read_rows(plot.FROZEN)
    assert len(verified) == 100
    valid = next(row for row in verified if row["paired_passed"] == "true")
    failed = [row for row in verified if row["paired_passed"] == "false"]
    assert [(r["profile_name"], float(r[plot.ENERGY])) for r in failed] == [
        ("andronic2018", 17.27)]
    for row in failed:
        assert row["plus_passed"] == row["minus_passed"] == "false"
    for row, field, replacement in (
        (valid, "Kminus_over_pi_minus", "0"), (valid, "K_minus_density_inv_fm3", "NaN"),
        (valid, "Kplus_over_pi_plus", "0.5"), (valid, "paired_passed", "false"),
        (valid, "minus_passed", "1"), (valid, "muB_MeV", "0"),
        (failed[0], "Kminus_over_pi_minus", "0.1"),
    ):
        mutated = [dict(r, **{field: replacement}) if r is row else r for r in verified]
        with pytest.raises(ValueError):
            plot.validate_rows(mutated, baseline)
    with pytest.raises(ValueError, match="duplicate"):
        plot.validate_rows([*verified, valid], baseline)
    with pytest.raises(ValueError, match="frozen energy grid"):
        plot.validate_rows(verified[:-1], baseline)


def test_render_uses_true_energies_and_keeps_gap(verified):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    observations = plot.read_rows(plot.EXPERIMENTAL_TABLE)
    fig, _ = plot.render(verified, observations, plot.load_profile("candidate_aps_v2"))
    try:
        top, bottom = fig.axes
        assert top.get_shared_x_axes().joined(top, bottom)
        assert top.get_ylim() == bottom.get_ylim()
        assert len(fig.legends) == 1
        for ax, ratio in zip(fig.axes, plot.RATIOS.values()):
            assert ax.get_xscale() == "log"
            curves = {line.get_gid(): line for line in ax.lines if line.get_gid()}
            assert set(curves) == set(plot.PROFILES)
            for profile, curve in curves.items():
                points = [r for r in verified if r["profile_name"] == profile]
                assert list(curve.get_xdata()) == [float(r[plot.ENERGY]) for r in points]
                y = curve.get_ydata()
                assert len(y) == 50
                assert [x for x, v in zip(curve.get_xdata(), y) if math.isnan(v)] == (
                    [17.27] if profile == "andronic2018" else [])
                for row, value in zip(points, y):
                    if not math.isnan(value):
                        assert value == float(row[ratio])
            rendered = sorted((float(x), float(y)) for container in ax.containers
                              for x, y in container.lines[0].get_xydata())
            assert rendered == sorted((float(r[plot.ENERGY]), float(r[ratio])) for r in observations)
    finally:
        plt.close(fig)
