"""Show both finite log slopes using sqrt(s_NN) explicitly; reuse the v1 support."""
from __future__ import annotations

import argparse
import hashlib
import io
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.analysis.relaxtime import plot_q0_charge_peak as peak
from scripts.plotting.plot_meta import deliver_figure
from scripts.plotting.plot_style import figure_style_context

OUT = peak.OUT.with_name("q0_charge_peak_20261214_v2")
REVIEW_PNG = "e94f50e80d370e8f9fbcade1430be1f0efb9154756ef29687319b5f9f0d2ee18"
REVIEW_PDF = "255c860eefda3cfdee8ae04a6403d49f139ecd31e2a3d71a5bfbb4693bb92e18"
RATE_LABELS = (
    r"$\frac{\Delta\ln G}{\Delta\ln\sqrt{s_{NN}}}$",
    r"$\frac{-\Delta\ln F}{\Delta\ln\sqrt{s_{NN}}}$",
)


def competition(points, rates):
    """Keep the v1 line artists and replace only the approved notation and key."""
    # size_override_reason: paired rows with distinct axes, an explicit reference and two fractions.
    fig, access = peak.competition(points, rates)
    left, right, lower_left, _ = fig.axes
    with figure_style_context(fig):
        left.get_legend().remove()
        lower_left.set_ylabel(r"$R_+/R_+(7.7\,\mathrm{GeV})$", labelpad=5, fontsize=14)
        for ax in (left, right):
            lines, _ = ax.get_legend_handles_labels()
            for line, label in zip(lines, RATE_LABELS, strict=True):
                line.set_label(label)
        # A single key applies to both panels. The fraction scaling keeps NN above 2 mm.
        handles, _ = right.get_legend_handles_labels()
        right.legend(handles, RATE_LABELS, fontsize=19.5, loc="upper right",
                     bbox_to_anchor=(.971, .956), handlelength=1.02, handletextpad=.22,
                     borderaxespad=0, borderpad=0, labelspacing=.30, frameon=False)
    return fig, access


def reviewed_hashes(fig):
    """Reproduce the approved PNG and its dateless PDF proof on the review system."""
    digests = {}
    with figure_style_context(fig):
        for fmt in ("png", "pdf"):
            buf = io.BytesIO()
            options = {"metadata": {"CreationDate": None}} if fmt == "pdf" else {}
            fig.savefig(buf, format=fmt, dpi=155, **options)
            digests[fmt] = hashlib.sha256(buf.getvalue()).hexdigest()
    return digests


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT, help="A new directory; never replace old figures.")
    parser.add_argument("--check-review", action="store_true",
                        help="Verify the two audit tables and both review hashes without writing any files.")
    args = parser.parse_args()
    if not args.check_review and args.out.exists():
        raise FileExistsError(args.out)

    rows, direct = peak.inputs()
    points = peak.vertices(rows)
    rates = peak.log_intervals(points)
    peak.base.require(peak.table_digest(points) == peak.VERTICES_SHA, "original 34 vertices changed")
    peak.base.require(peak.table_digest(rates) == peak.INTERVALS_SHA, "original 32 intervals changed")
    fig, access = competition(points, rates)
    try:
        if args.check_review:
            hashes = reviewed_hashes(fig)
            peak.base.require(hashes == {"png": REVIEW_PNG, "pdf": REVIEW_PDF},
                              f"review image mismatch: {hashes}")
            print(hashes)
            return
        print(deliver_figure(fig, args.out, peak.PROFILE, figure_id="q0_charge_peak_balance",
                             prescription_id=peak.base.ROUTE, direct_inputs=direct, accessibility=access))
    finally:
        peak.plt.close(fig)


if __name__ == "__main__":
    main()
