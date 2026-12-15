"""Thermal background and conserved-charge potentials, including the 17.27 GeV ratio gap."""
from __future__ import annotations
import argparse
import hashlib
import math
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter
from scripts.analysis.relaxtime import plot_q0_charge_pair as base
from scripts.plotting.plot_accessibility import accessibility_record
from scripts.plotting.plot_meta import direct_input_records, deliver_figure
from scripts.plotting.plot_style import configure_axis_ticks, figure_style_context, load_profile, style_context

PROFILE = load_profile("strict_aps_v2")
RUN = base.RESULTS / base.CASE
TABLE = RUN / "freezeout_ratios.csv"
TABLE_SHA = "2716f5183c305185c8aa931e3971305cf78078a541210e2e73cbddefc6bed962"
OUT = ROOT / "data/outputs/figures/relaxtime/meson_density/q0_thermal_background_20261214_v1"
REVIEW_SHA = "3c2880447c25ad76c2e935b835e20d8026858b45386284e2d85cb2bc3c89cd09"


def inputs():
    data = direct_input_records([TABLE, RUN / "run.json", RUN / "manifest.json", base.FROZEN,
                                 base.FROZEN.with_name("run.json"), base.FROZEN.with_name("manifest.json")])
    base.require(base.sha256_file(TABLE) == TABLE_SHA, "source version changed")
    return base.load_model(RUN), data



def background_rows(rows):
    """The ratio gate must not censor a valid thermal background."""
    out = []
    for path in base.PROFILES:
        active = [r for r in rows if r["profile_name"] == path and float(r[base.ENERGY]) <= 200.]
        base.require(len(active) == 44, f"background coverage: {path}")
        for r in active:
            e, t, b, q, s, residual = [float(r[k]) for k in (
                base.ENERGY, "T_MeV", "muB_MeV", "muQ_MeV", "muS_MeV", "background_residual")]
            base.require(all(math.isfinite(v) for v in (e,t,b,q,s,residual)) and 0 <= residual <= 1e-7,
                         f"bad background for {path} at {e}")
            out.append(dict(profile_name=path, E_GeV=e, T_MeV=t, muB_MeV=b, muQ_MeV=q, muS_MeV=s,
                            mu_pi_plus_MeV=q, mu_K_plus_MeV=q+s, background_residual=residual,
                            paired_ratio_passed=base.boolean(r["paired_passed"]),
                            source_point=r["point_path"], background_source_sha256=r["background_source_sha256"]))
    excluded = [(r["profile_name"],r["E_GeV"]) for r in out if not r["paired_ratio_passed"]]
    base.require(excluded == [("andronic2018",17.27)], "ratio-gap background lost")
    return out


def figure_one(values):
    # size_override_reason: four independent MeV axes share a single energy label.
    panels = (("T_MeV", r"$T_f$", (0,190), (0,40,80,120,160), .065,.935,"left"),
              ("muB_MeV", r"$\mu_B$", (0,900), (0,200,400,600,800), .94,.935,"right"),
              ("mu_pi_plus_MeV", r"$\mu_{\pi^+}$", (-10.8,1.1), (-10,-8,-6,-4,-2,0), .94,.20,"right"),
              ("mu_K_plus_MeV", r"$\mu_{K^+}$", (-15,218), (0,50,100,150,200), .94,.935,"right"))
    styles = base.CURVE_STYLES.select(base.PROFILES)
    with style_context(PROFILE) as context:
        fig, axes = plt.subplots(nrows=2,ncols=2,sharex=True,figsize=(6.75,5.4))
        context.bind(fig)
        fig.subplots_adjust(left=.138,right=.974,bottom=.129,top=.973,hspace=.082,wspace=.39)
        for i,(ax,spec) in enumerate(zip(axes.flat,panels)):
            field, label, ylim, ticks, xpos,ypos,anchor = spec
            if i >= 2:
                ax.axhline(0,color="#7C7C7C",linestyle=":",linewidth=.8,zorder=1)
            for style in styles:
                selected = [r for r in values if r["profile_name"] == style.series_id]
                x = [r["E_GeV"] for r in selected]
                y = [r[field] for r in selected]
                base.require(all(ylim[0]<v<ylim[1] for v in y), f"hidden {field}")
                ax.plot(x,y,**style.plot_kwargs(),lw=1.6,label=base.PROFILE_LABELS[style.series_id])
            ax.set_xscale("log")
            ax.set_xlim(2.08,240.)
            ax.set_ylim(*ylim)
            ax.xaxis.set_major_locator(FixedLocator([3,10,30,100,200]))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
            ax.yaxis.set_major_locator(FixedLocator(ticks))
            ax.set_ylabel(label+r" (MeV)",labelpad=3,fontsize=14)
            ax.text(xpos,ypos,"("+chr(97+i)+")", transform=ax.transAxes,va="top",ha=anchor)
            configure_axis_ticks(ax,PROFILE)
        axes[0,0].legend(loc="lower right",bbox_to_anchor=(.967,.06),
                         handlelength=1.9,labelspacing=.18,handletextpad=.38,
                         frameon=False,borderaxespad=0,borderpad=.12)
        fig.text(.555,.015,r"$\sqrt{s_{NN}}\;(\mathrm{GeV})$",fontsize=14,ha="center",va="bottom")
        access=accessibility_record([dict(value=s.series_id,color=s.color,noncolor_encoding=s.linestyle)
                                     for s in styles] +
                                    [dict(value="zero", color="#7C7C7C", noncolor_encoding=":")],
                                    backgrounds=["#FFFFFF"],background_scope="white axes")
    return fig,access


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT, help="A new single-figure directory.")
    parser.add_argument("--check-review", action="store_true", help="Only check the reviewed PNG.")
    args = parser.parse_args()
    if args.out.exists() and not args.check_review:
        raise FileExistsError(args.out)
    source, direct = inputs()
    fig, access = figure_one(background_rows(source))
    try:
        if args.check_review:
            import io
            buf = io.BytesIO()
            with figure_style_context(fig):
                fig.savefig(buf, format="png", dpi=155)
            digest = hashlib.sha256(buf.getvalue()).hexdigest()
            base.require(digest == REVIEW_SHA, f"unexpected review digest: {digest}")
            print(digest)
            return
        print(deliver_figure(fig, args.out, PROFILE, figure_id="q0_thermal_background",
                             prescription_id=base.ROUTE, direct_inputs=direct, accessibility=access))
    finally:
        plt.close(fig)


if __name__ == "__main__":
    main()
