"""Fig. 3 v3: audit support, label, unmodified reference geometry, markers and legibility."""
from pathlib import Path
import json
import sys

import pytest

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.analysis.relaxtime import plot_q0_charge_peak_v3 as v3
from scripts.plotting.plot_quality import measure_figure


@pytest.fixture(scope="module")
def figure():
    if not (v3.peak.RUN / "points").is_dir() or not (v3.v2.OUT / "plot_meta.json").is_file():
        pytest.skip("full q0 archive and v2 source required")
    fig, _, inputs = v3.build()
    try:
        yield fig, inputs
    finally:
        v3.peak.plt.close(fig)


def test_v3_reuses_original_records(figure):
    _, inputs = figure
    meta = json.loads((v3.v2.OUT / "plot_meta.json").read_text(encoding="utf-8"))
    assert inputs == meta["direct_inputs"] and len(inputs) == 6
    assert all(v3.sha(ROOT / item["path"]) == item["sha256"] for item in inputs)
    points = v3.peak.vertices(v3.peak.inputs()[0])
    rates = v3.peak.log_intervals(points)
    assert (len(points), len(rates)) == (34, 32)
    assert tuple(map(v3.peak.table_digest, (points, rates))) == v3.TABLES


def test_v3_figure_matches_shared_axis_proof(figure):
    fig, _ = figure
    assert list(fig.get_size_inches()) == [6.75, 5.5]
    assert v3.v2.reviewed_hashes(fig) == v3.REVIEW
    a, b, c, d = fig.axes
    assert a.get_ylabel() == "Interval-averaged\nlogarithmic slope"
    assert c.get_ylabel() == r"$R_+/R_+(7.7\,\mathrm{GeV})$"
    assert all(ax.get_legend() is None for ax in (a, c, d))
    expected = [r"$\frac{\Delta\ln G}{\Delta\ln\sqrt{s_{NN}}}$",
                r"$\frac{-\Delta\ln F}{\Delta\ln\sqrt{s_{NN}}}$"]
    assert [text.get_text() for text in b.get_legend().get_texts()] == expected
    for ax in (a, b):
        handles, labels = ax.get_legend_handles_labels()
        assert labels == expected
        assert [line.get_color() for line in handles] == ["#006c69", "#962356"]
        assert [line.is_dashed() for line in handles] == [False, True]
        assert all(len(line.get_xdata()) == 16 for line in handles)
    for ax, ref in ((c, 9.50), (d, 9.25)):
        curve, = [line for line in ax.lines if len(line.get_xdata()) == 17]
        pairs = dict(zip(curve.get_xdata(), curve.get_ydata(), strict=True))
        assert pairs[7.7] == 1.0 and max(pairs, key=pairs.get) == ref
        assert any(list(line.get_xdata()) == [ref] for line in ax.lines)


def test_v3_legibility(figure):
    fig, _ = figure
    quality = measure_figure(fig, intended_width_inches=6.75)
    assert quality["minimum_capital_numeral_height_mm"] >= 2.0
    assert quality["legend_curve_overlap_count"] == 0
    assert quality["legend_landmark_overlap_count"] == 0
    assert not quality["text_overlap_pairs"]
