"""Render the phase, ray and plane panels from retrieved remote results."""
from pathlib import Path
import sys
import os
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from scripts.plotting.plot_style import configure_axis_ticks, load_profile, style_context
from scripts.plotting.plot_meta import direct_input_records, deliver_figure
from scripts.plotting.plot_accessibility import accessibility_record

profile = load_profile("strict_aps_v2")
data = ROOT/"data/outputs/results/relaxtime/meson_density/bqs1218"
out = ROOT/"data/outputs/figures/relaxtime/meson_density"
checks = out / data.name
palette = ["#19588a","#bd470f","#00735d","#813781"]
styles = ["-","--","-.",":"]
inputs = []

def check_path(filename):
    checks.mkdir(parents=True, exist_ok=True)
    return checks / filename


def read(path):
    inputs.append(data/path)
    return pd.read_csv(data/path)

def save(fig, name, params, backgrounds=("#ffffff",)):
    access=accessibility_record([dict(value=s,color=c,noncolor_encoding=l) for s,c,l in params],
        backgrounds=list(backgrounds),background_scope="Axes and fill levels behind curves")
    for ax in fig.axes:
        configure_axis_ticks(ax,profile)
    key="bqs_"+name
    if "preview" in sys.argv:
        from scripts.plotting.plot_quality import measure_figure
        print(measure_figure(fig,intended_width_inches=6.75)["text_overlap_pairs"])
        fig.savefig(check_path(name+".png"),dpi=130)
    else:
        dest=out/(key+"_20261218_v1")
        if dest.exists() and "replace" not in sys.argv:
            raise FileExistsError("Use replace only for an authorized in-place replacement")
        # Only publish a complete, quality-checked render. Metadata goes last.
        with TemporaryDirectory(dir=out) as scratch:
            stage=Path(scratch)/"render"
            deliver_figure(fig,stage,profile,figure_id=key,prescription_id="q0_lambda_reference",
                           direct_inputs=direct_input_records(sorted(set(inputs))),accessibility=access)
            dest.mkdir(exist_ok=True)
            for name_out in ("fig.png","fig.pdf","plot_meta.json"):
                os.replace(stage/name_out,dest/name_out)
            print(dest)
    plt.close(fig)


def phase():
    fig,axes=plt.subplots(2,2,figsize=(6.75,5.15),sharex=True,sharey=True)
    ctx.bind(fig)
    fig.subplots_adjust(left=.11,right=.97,bottom=.137,top=.98,wspace=.1,hspace=.1)
    labels=[r"$\pi^+$",r"$K^+$",r"$K^-$",r"$W_{K^+}$"]
    for i,(a,k) in enumerate(zip(axes.flat,[4,9,10,10])):
        a.set(xlim=(0,1500),ylim=(-.13,1.28),xticks=[0,400,800,1200],yticks=[0,.5,1])
        a.text(.04,.95,"("+"abcd"[i]+")",transform=a.transAxes,va="top")
        for j,ch in enumerate(["pi_plus","K_plus","K_minus","K_plus"]):
            if (i<3 and j==3) or (i==3 and j not in [1,3]):
                continue
            d=read(f"w/p2/phase_{k}_{ch}.csv")
            y=d.delta if j!=3 else d.delta-.5*np.sin(2*d.delta)
            a.plot(d["lambda"],y/np.pi,styles[j],color=palette[j],lw=1.55,label=labels[j])
        if i in (2,3):
            a.legend(loc="upper right",frameon=False,ncol=2 if i==2 else 1,
                     labels=labels[:3] if i==2 else [r"$\delta_{K^+}/\pi$",r"$W_{K^+}/\pi$"],
                     handlelength=1.6,handletextpad=.38,columnspacing=.6,labelspacing=.21)
    for a in axes[:,0]:
        a.set_ylabel(r"$\delta_M/\pi$")
    fig.text(.54,.015,r"$\lambda\ (\mathrm{MeV})$",ha="center",va="bottom",fontsize=14)
    save(fig,"phase",zip(labels,palette,styles))

def rays():
    d=read("rays.csv")
    hr=read("w/hrg.csv")
    fig,axes=plt.subplots(2,2,figsize=(6.75,5.7),sharex=True)
    ctx.bind(fig)
    fig.subplots_adjust(left=.112,right=.975,bottom=.125,top=.98,wspace=.34,hspace=.135)
    for i,a in enumerate(axes.flat):
        key=["Rp","Rm"][i%2]
        for j,x in enumerate([(0,1),(2.5,4)][i//2]):
            for h,source in enumerate([d,hr]):
                g=source[source.x==x].sort_values("T")
                a.plot(g["T"],g[key],color=palette[j+2*(i//2)],lw=1.55 if not h else 1.25,
                       ls=["-","--"][h],marker="o" if j else None,ms=4.5,
                       markevery=(12,30),mfc="white",label=f"{x:g}")
        a.set(xlim=(45,220),xticks=[50,100,150,200],ylim=(0,[.8,.5,3.1,.31][i]))
        a.text(.87,.95,"("+"abcd"[i]+")",va="top",ha="right",transform=a.transAxes)
        a.set_ylabel([r"$K^+/\pi^+$",r"$K^-/\pi^-$"][i%2])
        if i%2==0:
            a.legend([a.lines[0],a.lines[2]], [r"$\mu_B/T="+str(a.lines[0].get_label())+"$",a.lines[2].get_label()],
                     loc="upper left",frameon=False,handlelength=1.7,handletextpad=.3)
        elif i==1:
            from matplotlib.lines import Line2D
            a.legend([Line2D([],[],color="#222222",ls=l) for l in ["-","--"]],
                     ["PNJL–GBU","HRG"],loc="upper left",frameon=False,handlelength=1.6,handletextpad=.3)
    fig.text(.54,.012,r"$T\ (\mathrm{MeV})$",ha="center",va="bottom",fontsize=14)
    save(fig,"rays",[(str(x),palette[j],f"row {j//2+1}, markers {j%2}") for j,x in enumerate([0,1,2.5,4])])

def plane():
    d=read("plane.csv")
    fig,axes=plt.subplots(1,2,figsize=(6.75,3.65),sharey=True)
    ctx.bind(fig)
    fig.subplots_adjust(left=.116,right=.97,bottom=.19,top=.88,wspace=.10)
    colors=["#fffbe8","#ebf6dc","#cfefd5","#ace5d3","#8ad5d3","#73c5d5","#70b5d0","#71a3ca","#7d92c6"]
    for i,ax in enumerate(axes):
        d=d[d["T"]>=50]
        z=d.pivot(index="T",columns="B",values=["Rp","Rm"][i])
        levels=[[.1,.2,.3,.4,.5,.6,.8,1.],[.025,.05,.075,.1,.15,.2,.25,.3]][i]
        ax.set_facecolor("#dedede")
        ax.contourf(z.columns,z.index,z,levels=[-1,*levels,100],colors=colors,corner_mask=False)

        anchors=[[(170,92),(240,117),(127,158),(324,149),(275,169),(360,172),(588,201),(737,179)],
                 [(715,111),(552,112),(340,110),(450,150),(358,168),(319,192),(203,194),(96,193)]][i]
        for val,pos in zip(levels,anchors):
            cs=ax.contour(z.columns,z.index,z,levels=[val],colors="#162433",linewidths=.65,corner_mask=False)
            if "mott" in sys.argv and i==1 and val==.2:
                pos=(460,197)
            ax.clabel(cs,manual=[pos],fmt="%g",fontsize=11,inline_spacing=3)
            cs.set_visible(False)
            for segment in cs.allsegs[0]:
                if len(segment):
                    ax.plot(*segment.T,color="#162433",lw=.65)
        ax.set(xticks=[0,300,600,900],ylim=(50,220),yticks=[50,100,150,200,220])
        ax.set_title([r"(a) $K^+/\pi^+$",r"(b) $K^-/\pi^-$"][i])
    axes[0].set_ylabel(r"$T\ (\mathrm{MeV})$")
    fig.text(.54,.012,r"$\mu_B\ (\mathrm{MeV})$",ha="center",va="bottom",fontsize=14)
    if "mott" in sys.argv:
        for i,ax in enumerate(axes):
            for meson,color,ls in [("K","#a11700","-"),("pi","#4f1381","--")]:
                ch=meson+["_plus","_minus"][i]
                roots=d[d["T"]>=100].pivot(index="T",columns="B",values="nroots_"+ch)
                assert (roots.diff().eq(-1).sum()==1).all() and not roots.diff().gt(0).any().any()
                upper=roots.diff().eq(-1).idxmax()
                ax.fill_between(upper.index,upper-2,upper,color=color,alpha=.22)
                ax.plot(upper.index,upper-1,color=color,ls=ls,lw=1.5,
                        label=("$K$" if meson=="K" else r"$\pi$")+" root loss")
            ax.legend(loc="lower left",frameon=False,fontsize=10,ncol=i+1,columnspacing=.8,handlelength=1.6)
        fig.savefig(check_path("mott_overlay.pdf"))
        fig.savefig(check_path("mott_overlay.png"),dpi=150)
        return
    if "overlay" in sys.argv:
        fr=pd.read_csv(data.parent/"q0_bqs_branch_20261215_v1/freezeout_ratios.csv")
        for ax in axes:
            for x in (1,2,2.5,3,4):
                ax.plot([50*x,220*x],[50,220],":",color="#555555",lw=.75)
            for (_,s),c in zip(fr.groupby("profile_name"),["#ab3300","#48116d"]):
                ax.plot(s.muB_MeV,s.T_MeV,color=c,lw=1.5)
                peak=s.loc[s.Kplus_over_pi_plus.idxmax()]
                ax.scatter(peak.muB_MeV,peak.T_MeV,color=c,s=20)
            ax.set_xlim(0,900)
        fig.savefig(check_path("internal_overlay.pdf"))
        return
    save(fig,"plane",[("ratio","#162433","numbered contours")],colors)

with style_context(profile) as ctx:
    {"phase":phase,"rays":rays,"plane":plane}[sys.argv[1]]()
