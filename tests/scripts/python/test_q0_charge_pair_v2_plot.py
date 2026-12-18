"""Check the 200 GeV view against the complete archived source, not mocks."""
import math
import sys
from pathlib import Path

import matplotlib
import pytest

matplotlib.use("Agg")
from matplotlib import pyplot as plt

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.analysis.relaxtime import plot_q0_charge_pair_v2 as view


@pytest.fixture(scope="module")
def plotted():
    source = view.base.RESULTS / view.base.CASE
    if not (source / "points").is_dir():
        pytest.skip("requires the full q0 charge-pair archive")
    model, obs, inputs = view.load_inputs()
    profile = view.load_profile("candidate_aps_v2")
    fig, _ = view.render(model, obs, profile)
    try:
        yield fig, model, obs, inputs
    finally:
        plt.close(fig)


def test_v2_native_layout_and_data_identity(plotted):
    fig, rows, obs, inputs = plotted
    assert len(rows) == 100
    assert len(obs) == 28
    assert len(inputs) == 13
    assert list(fig.get_size_inches()) == pytest.approx([6.75, 5.45])
    assert len(fig.axes) == 2 and not fig.legends
    for ax in fig.axes:
        assert ax.get_legend() is not None
        assert ax.get_xscale() == "log"
        assert ax.get_xlim() == pytest.approx((2.08, 240.))
        assert ax.get_ylim() == pytest.approx(view.base.YLIM)
        assert max(float(r[view.base.ENERGY]) for r in rows) == 5020.


def test_v2_actual_vertices_keep_the_gap(plotted):
    fig, rows, _, _ = plotted
    for ax, field in zip(fig.axes, view.base.RATIOS.values()):
        curves = {line.get_gid():line for line in ax.lines if line.get_gid()}
        assert set(curves)==set(view.base.PROFILES)
        for path, line in curves.items():
            source = [r for r in rows if r["profile_name"]==path and float(r[view.base.ENERGY])<=200.]
            assert len(source) == len(line.get_xdata()) == 44
            assert list(line.get_xdata()) == [float(r[view.base.ENERGY]) for r in source]
            assert [x for x,y in line.get_xydata() if math.isnan(y)] == (
                [17.27] if path == "andronic2018" else [])
            for observed, expected in zip(line.get_ydata(), source):
                if not math.isnan(observed):
                    assert observed == float(expected[field])


def test_v2_all_measurements_and_uncertainty_stems(plotted):
    fig, _, obs, _ = plotted
    for ax, (sign, field) in zip(fig.axes, view.base.RATIOS.items()):
        assert len(ax.containers) == 4
        assert {c.lines[0].get_marker() for c in ax.containers} == {"o", "s", "D", "^"}
        by_position = {(float(r[view.base.ENERGY]),float(r[field])):r for r in obs}
        assert len(by_position) == 28
        for c in ax.containers:
            marker, caps, bars = c.lines
            assert len(caps) == 2 and len(bars) == 1
            stems = bars[0].get_segments()
            assert len(stems) == len(marker.get_xydata())
            for (x,y), stem in zip(marker.get_xydata(), stems):
                point = by_position.pop((x,y))
                assert stem[0] == pytest.approx((x, y-float(point[sign+"_error_low"])))
                assert stem[1] == pytest.approx((x, y+float(point[sign+"_error_high"])))
        assert not by_position
