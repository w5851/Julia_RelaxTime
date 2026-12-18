"""A notation-only figure revision: unchanged geometry, shared key, no extra energy variable."""
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.analysis.relaxtime import plot_q0_charge_peak as v1
from scripts.analysis.relaxtime import plot_q0_charge_peak_v2 as v2
from scripts.plotting.plot_quality import measure_figure


@pytest.fixture(scope="module")
def data():
    if not (v1.RUN / "points").is_dir():
        pytest.skip("full q0 archive needed for figure checks")
    rows, direct = v1.inputs()
    assert len(rows) == 100 and len(direct) == 6
    vertices = v1.vertices(rows)
    return vertices, v1.log_intervals(vertices)


@pytest.fixture(scope="module")
def figure(data):
    fig, _ = v2.competition(*data)
    try:
        yield fig
    finally:
        v1.plt.close(fig)


def test_both_audit_tables_identical(data):
    vertices, rates = data
    assert len(vertices) == 34 and v1.table_digest(vertices) == v1.VERTICES_SHA
    assert len(rates) == 32 and v1.table_digest(rates) == v1.INTERVALS_SHA
    assert v2.OUT != v1.OUT


def test_all_line_and_marker_positions_unchanged(data, figure):
    old, _ = v1.competition(*data)
    try:
        assert list(figure.get_size_inches()) == [6.75, 5.5]
        assert sum(len(ax.lines) for ax in figure.axes) == 14
        for first, second in zip(old.axes, figure.axes, strict=True):
            assert first.get_position().bounds == second.get_position().bounds
            assert first.get_xlim() == second.get_xlim() and first.get_ylim() == second.get_ylim()
            for original, revised in zip(first.lines, second.lines, strict=True):
                assert list(original.get_xdata()) == list(revised.get_xdata())
                assert list(original.get_ydata()) == list(revised.get_ydata())
                for field in ("color", "linestyle", "linewidth", "marker", "markersize"):
                    getter = f"get_{field}"
                    assert getattr(original, getter)() == getattr(revised, getter)()
    finally:
        v1.plt.close(old)


def test_shared_fractions_and_reference_are_explicit(figure):
    a, b, c, d = figure.axes
    assert all(ax.get_legend() is None for ax in (a, c, d))
    expected = [r"$\frac{\Delta\ln G}{\Delta\ln\sqrt{s_{NN}}}$",
                r"$\frac{-\Delta\ln F}{\Delta\ln\sqrt{s_{NN}}}$"]
    assert [text.get_text() for text in b.get_legend().get_texts()] == expected
    for ax in (a, b):
        handles, labels = ax.get_legend_handles_labels()
        assert labels == expected
        assert [line.get_color() for line in handles] == ["#006c69", "#962356"]
        assert [line.is_dashed() for line in handles] == [False, True]
    assert a.get_ylabel() == "Average log slope"
    assert c.get_ylabel() == r"$R_+/R_+(7.7\,\mathrm{GeV})$"


def test_no_legend_collision_or_small_subscripts(figure):
    quality = measure_figure(figure, intended_width_inches=6.75)
    assert quality["minimum_capital_numeral_height_mm"] >= 2.0
    assert quality["legend_curve_overlap_count"] == 0
    assert quality["legend_landmark_overlap_count"] == 0
    assert not quality["text_overlap_pairs"]
