"""Charge balance near the sampled K+/pi+ maxima; no model computation.

Each upper panel connects interval-averaged rates at geometric midpoints.
The lower panels divide by the ratio at 7.7 GeV on the same freeze-out path.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator

from scripts.analysis.relaxtime import plot_q0_charge_pair as base
from scripts.plotting.plot_accessibility import accessibility_record
from scripts.plotting.plot_meta import deliver_figure, direct_input_records
from scripts.plotting.plot_style import configure_axis_ticks, figure_style_context, load_profile, style_context

PROFILE = load_profile("strict_aps_v2")
RUN = base.RESULTS / base.CASE
TABLE = RUN / "freezeout_ratios.csv"
OUT = ROOT / "data/outputs/figures/relaxtime/meson_density/q0_charge_peak_20261214_v1"
SOURCE_SHA = "2716f5183c305185c8aa931e3971305cf78078a541210e2e73cbddefc6bed962"
REVIEW_SHA = "3a75990445f8c86dd330c3d671851ac590704d9344e71fb75378724e7f9e3948"
VERTICES_SHA = "0c9316ae6ca9c575a9881978316720191dd212ff781fa6c6044bcbadbbc907d6"
INTERVALS_SHA = "947b044503e32b99d8476898cc64bacbccc9fcfa8189f76ee4928e951961bfc0"
REFERENCE_GEV = 7.7
GRID_PEAK_GEV = {"cleymans2006": 9.5, "andronic2018": 9.25}


def inputs():
    files = direct_input_records([
        TABLE, RUN / "run.json", RUN / "manifest.json", base.FROZEN,
        base.FROZEN.with_name("run.json"), base.FROZEN.with_name("manifest.json"),
    ])
    base.require(base.sha256_file(TABLE) == SOURCE_SHA, "source version changed")
    return base.load_model(RUN), files


def support(rows, path):
    curve = [r for r in rows if r["profile_name"] == path and 6.27 <= float(r[base.ENERGY]) <= 12.32]
    energies = [float(r[base.ENERGY]) for r in curve]
    base.require(len(curve) == 17 and all(base.boolean(r["paired_passed"]) for r in curve),
                 f"incomplete paired support for {path}")
    base.require(energies == sorted(set(energies)) and energies[0] == 6.27 and energies[-1] == 12.32
                 and REFERENCE_GEV in energies, f"invalid reference or energy order for {path}")
    return curve


def vertices(rows):
    """Keep all original ratio samples and the cumulative log identity for audit."""
    data = []
    for path in base.PROFILES:
        selected = support(rows, path)
        ref = next(r for r in selected if float(r[base.ENERGY]) == REFERENCE_GEV)
        p0, m0 = (float(ref[k]) for k in base.RATIOS.values())
        g0, f0 = math.sqrt(p0 * m0), math.sqrt(p0 / m0)
        for row in selected:
            p, m = (float(row[k]) for k in base.RATIOS.values())
            g, f = math.sqrt(p * m), math.sqrt(p / m)
            growth, loss, net = 100 * math.log(g / g0), -100 * math.log(f / f0), 100 * math.log(p / p0)
            error = growth - loss - net
            base.require(abs(error) < 1e-12, "bad log decomposition")
            data.append(dict(profile_name=path, E_GeV=float(row[base.ENERGY]), Rplus=p, Rminus=m,
                             G=g, F=f, G0=g0, F0=f0, Rplus0=p0, growth=growth, loss=loss, net=net,
                             ratio=p / p0, identity_error=error))
        peak = max((r for r in data if r["profile_name"] == path), key=lambda r: r["ratio"])
        base.require(peak["E_GeV"] == GRID_PEAK_GEV[path], "sampled maximum changed")
    return data


def log_intervals(points):
    """Evaluate a and b between neighbors; never align a slope to its left endpoint."""
    out = []
    for path in base.PROFILES:
        curve = [r for r in points if r["profile_name"] == path]
        for left, right in zip(curve, curve[1:]):
            x0, x1 = left["E_GeV"], right["E_GeV"]
            p0, m0 = left["Rplus"], left["Rminus"]
            p1, m1 = right["Rplus"], right["Rminus"]
            g0, g1 = left["G"], right["G"]
            f0, f1 = left["F"], right["F"]
            step = math.log(x1 / x0)
            a = math.log(g1 / g0) / step
            b = -math.log(f1 / f0) / step
            # Independent finite differences of the original signed ratios.
            slope_plus = (math.log(p1) - math.log(p0)) / (math.log(x1) - math.log(x0))
            slope_minus = (math.log(m1) - math.log(m0)) / (math.log(x1) - math.log(x0))
            err_p = (a - b) - slope_plus
            err_m = (a + b) - slope_minus
            base.require(max(abs(err_p), abs(err_m)) < 1e-12, "log-factor identity failed")
            out.append(dict(profile_name=path, E0_GeV=x0, E1_GeV=x1, Egeom_GeV=math.sqrt(x0 * x1),
                            Rplus0=p0, Rminus0=m0, Rplus1=p1, Rminus1=m1, G0=g0, G1=g1, F0=f0, F1=f1,
                            a=a, b=b, a_minus_b=a-b, a_plus_b=a+b, slope_plus=slope_plus,
                            slope_minus=slope_minus, identity_error_plus=err_p, identity_error_minus=err_m))
        rates = [r for r in out if r["profile_name"] == path]
        turns = [l["E1_GeV"] for l, r in zip(rates, rates[1:]) if l["a_minus_b"] > 0 > r["a_minus_b"]]
        base.require(len(rates) == 16 and turns == [GRID_PEAK_GEV[path]], f"bad sign change: {path}")
    return out


def axis(ax, yrange, yticks):
    ax.set_xlim(6.06, 12.57)
    ax.set_ylim(*yrange)
    ax.xaxis.set_major_locator(FixedLocator([7, 8, 9, 10, 11, 12]))
    ax.yaxis.set_major_locator(FixedLocator(yticks))
    configure_axis_ticks(ax, PROFILE)


def baseline(ax, y=0):
    ax.axhline(y, color="#777777", lw=.75, ls=":", zorder=1)


def accessibility(terms):
    return accessibility_record([dict(value=k, color=c, noncolor_encoding=m) for k, c, m in terms],
                                backgrounds=["#FFFFFF"], background_scope="white axes")


def competition(points, rates):
    # size_override_reason: two distinct ordinate scales and the full reference-energy label.
    styles=base.CURVE_STYLES.select(base.PROFILES)
    items=(("a","#006c69","-",r"$\Delta\ln G/\Delta\ln E$"),
           ("b","#962356","--",r"$-\Delta\ln F/\Delta\ln E$"))
    with style_context(PROFILE) as context:
        fig,axes=plt.subplots(nrows=2,ncols=2,sharex=True,sharey="row",figsize=(6.75,5.50))
        context.bind(fig)
        fig.subplots_adjust(left=.13,right=.978,bottom=.125,top=.974,hspace=.078,wspace=.085)
        for i,style in enumerate(styles):
            top,bottom=axes[:,i]
            path=style.series_id
            data=[r for r in points if r["profile_name"]==path]
            pairs=[r for r in rates if r["profile_name"]==path]
            peak=max(data,key=lambda r:r["ratio"])
            px,py=peak["E_GeV"],peak["ratio"]
            axis(top,(.094,1.066),[.2,.4,.6,.8,1.])
            axis(bottom,(.936,1.034),[.94,.96,.98,1.,1.02])
            for ax in (top,bottom):
                ax.axvline(px,color="#888888",ls=(0,(4,3)),lw=.75,zorder=1)
            baseline(bottom,1)
            for key,color,dash,label in items:
                top.plot([r["Egeom_GeV"] for r in pairs],[r[key] for r in pairs],
                         ls=dash if key=="a" else (0,(2.8,1.65)),
                         linewidth=1.55,color=color,label=label,zorder=2 if key=="a" else 3)
            bottom.plot([r["E_GeV"] for r in data],[r["ratio"] for r in data],
                        **style.plot_kwargs(),lw=1.65,label=base.PROFILE_LABELS[path])
            bottom.plot(px,py,color=style.color,marker="o" if i==0 else "s",ms=5.8,
                        linestyle="none",zorder=5)
            bottom.text(px,1.026,f"{px:.2f} GeV",ha="center",va="center",
                        bbox=dict(facecolor="white",edgecolor="none",pad=.3))
            top.text(.038,.944,"(a) Cleymans" if i==0 else "(b) Andronic",
                     transform=top.transAxes,va="top",ha="left")
            bottom.text(.946,.105,"(c)" if i==0 else "(d)",
                        transform=bottom.transAxes,va="bottom",ha="right")
        axes[0,0].legend(loc="lower left",bbox_to_anchor=(.024,.034),handlelength=1.28,
                         handletextpad=.32,labelspacing=.17,frameon=False,borderaxespad=0,borderpad=.1)
        axes[0,0].set_ylabel("Average log slope",labelpad=5)
        axes[1,0].set_ylabel(r"$R_+(E)/R_+(7.7\,\mathrm{GeV})$",labelpad=5,fontsize=14)
        fig.text(.55,.015,r"$\sqrt{s_{NN}}\;(\mathrm{GeV})$",fontsize=14,ha="center",va="bottom")
        access=accessibility([(k,c,dash) for k,c,dash,_ in items]
                             + [("peak energy", "#888888", "vertical dashed"),
                                ("reference ratio", "#777777", "horizontal dotted")]
                             + [(s.series_id, s.color, s.linestyle + " with " + landmark)
                                for s, landmark in zip(styles, ("circle at peak", "square at peak"))])
    return fig,access


def table_digest(rows):
    """Use the exact UTF-8 CSV format of the original 34-vertex and 32-interval audits."""
    buf = io.StringIO(newline="")
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return hashlib.sha256(buf.getvalue().encode("utf-8")).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT, help="A fresh single-figure directory.")
    parser.add_argument("--check-review", action="store_true",
                        help="Verify both scientific audit tables and the reviewed 155 dpi preview in memory.")
    args = parser.parse_args()
    if args.out.exists() and not args.check_review:
        raise FileExistsError(args.out)
    source, direct = inputs()
    points = vertices(source)
    rates = log_intervals(points)
    fig, access = competition(points, rates)
    try:
        if args.check_review:
            base.require(table_digest(points) == VERTICES_SHA, "reviewed vertex rows changed")
            base.require(table_digest(rates) == INTERVALS_SHA, "reviewed interval rows changed")
            buf = io.BytesIO()
            with figure_style_context(fig):
                fig.savefig(buf, format="png", dpi=155)
            digest = hashlib.sha256(buf.getvalue()).hexdigest()
            base.require(digest == REVIEW_SHA, f"unexpected review digest: {digest}")
            print(digest)
            return
        print(deliver_figure(fig, args.out, PROFILE, figure_id="q0_charge_peak_balance",
                             prescription_id=base.ROUTE, direct_inputs=direct, accessibility=access))
    finally:
        plt.close(fig)


if __name__ == "__main__":
    main()
