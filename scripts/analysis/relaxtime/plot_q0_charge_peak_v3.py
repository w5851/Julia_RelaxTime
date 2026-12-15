"""Reviewed diagnostic figure 3: label-only successor of q0_charge_peak_20261214_v2."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = next(d for d in Path(__file__).resolve().parents if (d/"scripts/plotting/plot_meta.py").is_file())
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.analysis.relaxtime import plot_q0_charge_peak_v2 as v2
from scripts.plotting.plot_meta import deliver_figure
from scripts.plotting.plot_style import figure_style_context

peak = v2.peak
require = peak.base.require
LABEL = "Interval-averaged\nlogarithmic slope"
REVIEW = dict(png="f53e7844407acb18d30930363ee5b1bdd54d2f111453f21d8fc65aae482b81e9",
              pdf="18da62b3b01628edfb357410d0b1b02444a4c5801ad612a02abf7faccd7e9341")
OLD_META = "7b6d62d7014bf5bdaff6b96168888a4a7bd68c37b13e40d2160b230074b6f783"
TABLES = ("0c9316ae6ca9c575a9881978316720191dd212ff781fa6c6044bcbadbbc907d6",
          "947b044503e32b99d8476898cc64bacbccc9fcfa8189f76ee4928e951961bfc0")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def geometry(fig):
    """Track every series, linestyle, sample, reference marker, text, legend and axis."""
    def line(l):
        return (tuple(l.get_xdata()), tuple(l.get_ydata()), l.get_linewidth(), l.get_linestyle(),
                l.get_marker(), l.get_markersize(), l.get_color(), l.get_label(), l.get_zorder())

    def labels(texts):
        return tuple((t.get_text(), t.get_position(), t.get_fontsize()) for t in texts)
    return tuple((tuple(ax.get_position().bounds), tuple(ax.get_xlim()), tuple(ax.get_ylim()),
                  tuple(line(l) for l in ax.lines), labels(ax.texts), ax.get_xlabel(),
                  labels(ax.get_legend().get_texts()) if ax.get_legend() else (),
                  ax.get_ylabel() if i else None) for i, ax in enumerate(fig.axes)), labels(fig.texts)


def build():
    meta = v2.OUT / "plot_meta.json"
    require(sha(meta) == OLD_META, "unexpected baseline metadata")
    old = json.loads(meta.read_text(encoding="utf-8"))
    for record in old["outputs"].values():
        require(sha(v2.OUT / record["path"]) == record["sha256"], "baseline changed")
    rows, direct = peak.inputs()
    require(old["direct_inputs"] == direct, "must use the six reviewed direct inputs")
    points = peak.vertices(rows)
    rates = peak.log_intervals(points)
    require((len(points), len(rates)) == (34, 32), "support changed")
    require(tuple(map(peak.table_digest, (points, rates))) == TABLES, "data changed")
    # size_override_reason: preserve the reviewed 6.75 x 5.50 in peak/interval panel grid.
    fig, access = v2.competition(points, rates)
    require(v2.reviewed_hashes(fig) == dict(png=v2.REVIEW_PNG, pdf=v2.REVIEW_PDF), "v2 proof mismatch")
    before = geometry(fig)
    require(sum(len(ax.lines) for ax in fig.axes) == 14, "unexpected v2 series")
    require(fig.axes[0].get_ylabel() == "Average log slope", "unexpected v2 label")
    with figure_style_context(fig):
        fig.set_dpi(155)
        fig.axes[0].yaxis.label.set_text(LABEL)
        fig.canvas.draw()
    require(before == geometry(fig), "non-label change")
    require(v2.reviewed_hashes(fig) == REVIEW, "two-line label proof mismatch")
    return fig, access, direct


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--out", type=Path, help="A new directory; never reuse existing output.")
    action.add_argument("--check-review", action="store_true")
    args = parser.parse_args()
    if args.out and args.out.exists():
        raise FileExistsError(args.out)
    fig, access, direct = build()
    try:
        if args.check_review:
            print(json.dumps(REVIEW))
        else:
            print(deliver_figure(fig, args.out, peak.PROFILE, figure_id="q0_charge_peak_balance",
                                 prescription_id=peak.base.ROUTE, direct_inputs=direct, accessibility=access))
    finally:
        peak.plt.close(fig)


if __name__ == "__main__":
    main()
