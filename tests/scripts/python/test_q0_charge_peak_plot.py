"""Original sample maxima, exact segment indexing and path-specific normalization."""
import math
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.analysis.relaxtime import plot_q0_charge_peak as peak


@pytest.fixture(scope="module")
def raw():
    if not (peak.RUN / "points").is_dir():
        pytest.skip("full q0 archive needed for figure checks")
    rows, source_files = peak.inputs()
    assert len(rows) == 100 and len(source_files) == 6
    return rows


@pytest.fixture(scope="module")
def checked(raw):
    points = peak.vertices(raw)
    intervals = peak.log_intervals(points)
    assert len(points) == 34 and len(intervals) == 32
    return points, intervals


def test_each_path_uses_its_own_7p7_energy_reference(raw, checked):
    points, _ = checked
    for name in peak.base.PROFILES:
        inputs = {float(r[peak.base.ENERGY]): r for r in raw if r["profile_name"] == name}
        p0 = float(inputs[7.7]["Kplus_over_pi_plus"])
        selected = [r for r in points if r["profile_name"] == name]
        assert len(selected) == 17
        for r in selected:
            src = inputs[r["E_GeV"]]
            p, m = float(src["Kplus_over_pi_plus"]), float(src["Kminus_over_pi_minus"])
            assert r["Rplus0"] == p0
            assert r["ratio"] == p / p0
            assert r["G"] == math.sqrt(p*m)
            assert r["F"] == math.sqrt(p/m)
            assert r["growth"] - r["loss"] == pytest.approx(r["net"], abs=1e-12)
        anchor, = [r for r in selected if r["E_GeV"] == 7.7]
        assert anchor["ratio"] == 1


def test_true_interval_midpoints_and_peak_reversals(checked):
    points, intervals = checked
    expected = {"cleymans2006": (9.50, .00406874555, -.00779050951),
                "andronic2018": (9.25, .01117363604, -.00864620898)}
    for name, (energy, before, after) in expected.items():
        samples = [r for r in points if r["profile_name"] == name]
        slopes = [r for r in intervals if r["profile_name"] == name]
        assert len(slopes) == 16
        for left, right, r in zip(samples[:-1], samples[1:], slopes, strict=True):
            x, y = left["E_GeV"], right["E_GeV"]
            assert (r["E0_GeV"], r["E1_GeV"]) == (x, y)
            assert r["Egeom_GeV"] == math.sqrt(x*y)
            for key, sign in [("Rplus", -1), ("Rminus", 1)]:
                target = math.log(right[key]/left[key]) / math.log(y/x)
                assert r["a"] + sign*r["b"] == pytest.approx(target, abs=1e-12)
        assert max(samples, key=lambda r:r["Rplus"])["E_GeV"] == energy
        assert next(r["a_minus_b"] for r in slopes if r["E1_GeV"] == energy) == pytest.approx(before)
        assert next(r["a_minus_b"] for r in slopes if r["E0_GeV"] == energy) == pytest.approx(after)


def test_reject_failed_support_and_wrong_reference(raw):
    ref = next(r for r in raw if float(r[peak.base.ENERGY]) == 7.7)
    for changes in ({"paired_passed": "false"}, {peak.base.ENERGY: "7.71"}):
        with pytest.raises(ValueError):
            peak.vertices([dict(r, **changes) if r is ref else r for r in raw])


def test_reviewed_curves_and_labels(checked):
    points, intervals = checked
    fig, _ = peak.competition(points, intervals)
    try:
        assert len(fig.axes) == 4
        assert list(fig.get_size_inches()) == pytest.approx([6.75, 5.50])
        assert fig.axes[0].get_ylabel() == "Average log slope"
        assert fig.axes[2].get_ylabel() == r"$R_+(E)/R_+(7.7\,\mathrm{GeV})$"
        assert [ax.get_legend() is not None for ax in fig.axes] == [True, False, False, False]
        for i, path in enumerate(peak.base.PROFILES):
            top, low = fig.axes[i], fig.axes[i+2]
            samples = [r for r in points if r["profile_name"] == path]
            slopes = [r for r in intervals if r["profile_name"] == path]
            for ax in (top, low):
                assert list(ax.lines[0].get_xdata()) == [peak.GRID_PEAK_GEV[path]] * 2
            for j, field in enumerate(("a", "b"), 1):
                line = top.lines[j]
                assert line.get_marker() in (None, "", "None")
                assert list(line.get_xdata()) == [r["Egeom_GeV"] for r in slopes]
                assert list(line.get_ydata()) == [r[field] for r in slopes]
            curve, = [line for line in low.lines if line.get_gid() == path]
            assert list(curve.get_xdata()) == [r["E_GeV"] for r in samples]
            assert list(curve.get_ydata()) == [r["ratio"] for r in samples]
            marker, = [line for line in low.lines if line.get_marker() in ("o", "s")]
            assert list(marker.get_xdata()) == [peak.GRID_PEAK_GEV[path]]
            assert list(marker.get_ydata()) == [max(r["ratio"] for r in samples)]
    finally:
        peak.plt.close(fig)
