"""Render the revised PNJL transport figures from frozen numerical results."""
from __future__ import annotations
import argparse, csv, json, math, sys
from pathlib import Path
from dataclasses import replace

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.text import Text
from matplotlib.ticker import FixedLocator, MaxNLocator, ScalarFormatter, LogLocator
from scripts.plotting.plot_series import SeriesStyle, SeriesStyleRegistry
from scripts.plotting.plot_style import load_profile, configure_axis_ticks
from scripts.plotting.plot_manifest import (build_manifest,input_record,
    generator_record,runtime_record,write_manifest)
from scripts.plotting.plot_quality import export_figure,placement_limits
from scripts.plotting.plot_meta import deliver_figure,direct_input_records
from scripts.plotting.plot_accessibility import accessibility_record
from scripts.plotting.plot_bundle import build_bundle
from scripts.plotting.validate_plot_artifact import validate_manifest,validate_manifest_record
from scripts.plotting import transport_panels as panels
from scripts.plotting.review_vector_delivery import (
    COLOR_ROUTE, add_vector_arguments, add_vector_pdf, read_accepted_review,
    require_fresh_case, require_paired_vector_arguments,
)
from scripts.plotting.publication_review import (
    REVIEW_COLORS, figure_context, grayscale_review_record, register_shared_series_styles, write_sop_snapshot,
)

COLORS=REVIEW_COLORS
STEMS = dict(spectra='pion_kaon_spectra', relaxation='relaxation_times',
             transport='transport_coefficients', fixed_T='transport_fixed_T',
             mechanism='mott_transport_mechanism')
KINDS = tuple(STEMS)
SPECTRAL_XI = (-.3, 0., .3)
SPECTRAL_STYLES = SeriesStyleRegistry('ward_moller_spectra_xi_v1', tuple(
    style
    for xi, color, line in zip(SPECTRAL_XI, COLORS, ('-', '--', '-.'))
    for style in (SeriesStyle(f'spectrum.{xi:g}', color, line),
                  SeriesStyle(f'mott_root.{xi:g}', color, 'None', 'o'))
))
MECHANISM_STYLES = SeriesStyleRegistry('ward_moller_mechanism_lines_v1', (
    SeriesStyle('pion_mass', COLORS[0], '-', 'o'),
    SeriesStyle('pion_threshold', '#333333', '--'),
    SeriesStyle('sigma_left', COLORS[0], '-'),
    SeriesStyle('sigma_right', COLORS[1], '--'),
    SeriesStyle('total_rate', '#222222', '-', 'o'),
    SeriesStyle('net_species', '#222222', 'None', 'o'),
))
MECHANISM_LINES = {style.series_id: style for style in MECHANISM_STYLES.styles}
MECHANISM_FILES = ('mechanism_spectrum.csv', 'mechanism_poles.csv', 'mechanism_thermal_areas.csv',
                   'mechanism_transport.csv', 'mott_window_summary.csv', 'mott_species_decomposition.csv')

def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def n(row,field):return float(row[field])

def declared_legends(quality,scope):
    return [dict(legend_index=item['legend_index'],host_axes_index=item['host_axes_index'],
        title=item['title'],labels=item['labels'],placement='in_axes' if item['host_axes_index'] is not None else 'outside_axes',
        location='declared clear panel corner',scope=scope) for item in quality['legend_layout']]

def prepare_figure_fonts(fig):
    # Legends added after a bound style context inherit Matplotlib defaults.
    # Bind their ordinary and mathematical faces to the same manuscript fonts.
    for artist in fig.findobj(match=Text):
        artist.set_fontfamily('Times New Roman')
        artist.set_math_fontfamily('stix')
    fig.set_dpi(600)

def export_record(fig, stem, profile, input_paths, calculation_sha, *, description, axes,
                  series, registry, acceptance=None, placements=None, panel_specs=None):
    prepare_figure_fonts(fig)
    outputs, quality = export_figure(fig, stem, profile, formats=['png'], intended_width_inches=6.75)
    outputs[0]['role'] = 'color_review'
    outputs.append(grayscale_review_record(stem.with_suffix('.png')))
    series_styles=register_shared_series_styles(series, registry)
    rendering=dict(column='double_column',figure_size_inches=quality['figure_size_inches'],
        size_override_reason=description,quality=quality,placement_limits=placement_limits(quality,profile,outputs),
        legend_policy='declared_geometry_checked',legend_placements=placements or declared_legends(quality,description),
        legend_outside=all(not item['overlapped_axes'] for item in quality['legend_layout']),
        color_route=COLOR_ROUTE,
        delivery_stage='png_review',vector_delivery_pending=True,review_contract='prd_review_v1',
        accessibility=accessibility_record([dict(value=str(i),color=c,noncolor_encoding=style)
             for i,(c,style) in enumerate(zip(COLORS,('-','--','-.')))],
            backgrounds=['#ffffff'],background_scope='opaque white panel backgrounds'),
        path_simplification=False,panel_specs=panel_specs or [],
        series_styles=series_styles,
        series_identity_scope='shared style identities refer to the panel series and selected frozen rows')
    record=build_manifest(asset_id='ward_moller_'+stem.name,figure_family='pnjl_transport_manuscript',
        case_slug=stem.parent.name,figure_mode='audit',semantic_status='new_prescription_computed_samples',
        style_profile=profile.profile_id,publication_scope='internal_review',
        generator=generator_record(__file__,command=' '.join(sys.argv),
            runtime=runtime_record({'matplotlib':matplotlib.__version__})),
        inputs=[input_record(path,role=role) for path,role in input_paths],outputs=outputs,axes=axes,series=series,
        selection_rule=description,interpolation_policy='none',connector_policy='forbidden',
        missing_value_policy='reject missing/nonfinite/duplicate rows',
        validation=dict(finite=True,duplicate_keys=True,support=True,strict_gate=False),
        rendering=rendering,calculation_sha=calculation_sha)
    record.update(manuscript_eligible=False,current_publication_layer=False,delivery_stage='png_review',
        vector_delivery_pending=True,solver_called=False,canonical_data_modified=False)
    if acceptance is not None:
        add_vector_pdf(record, acceptance, figure=fig, stem=stem, profile=profile, root=ROOT)
    errors=validate_manifest_record(record)
    if errors:raise ValueError(stem.name+': '+'; '.join(errors))
    print(json.dumps({'figure':stem.name,'glyph_mm':quality['minimum_capital_numeral_height_mm'],
                      'text_overlaps':quality['text_overlap_pairs'],'legend_curves':quality['legend_curve_overlap_count']}),flush=True)
    plt.close(fig)
    return record

def render_spectra(source,mott,profile):
    data=rows(source);roots=rows(mott)
    with figure_context(profile,compact=True) as context:
        fig,axs=plt.subplots(2,2,figsize=(6.75,4.2),sharex=True,sharey='row')
        context.bind(fig);fig.subplots_adjust(left=.132,right=.978,bottom=.144,top=.923,wspace=.11,hspace=.24)
        for col,meson in enumerate(('pi','K')):
            energy = axs[0, col]
            threshold_label = r'$M_u+M_d$' if col == 0 else r'$M_u+M_s$'
            mass_label = r'$M_\pi$' if col == 0 else r'$M_K$'
            energy.text(.065, .80 if col == 0 else .805, threshold_label, transform=energy.transAxes, fontsize=13)
            energy.text(.065, .17 if col == 0 else .40, mass_label, transform=energy.transAxes, fontsize=13)
            for xi, style, mott_style in zip(SPECTRAL_XI, SPECTRAL_STYLES.styles[::2], SPECTRAL_STYLES.styles[1::2]):
                subset=sorted([r for r in data if r['meson']==meson and abs(n(r,'xi')-xi)<1e-9],key=lambda r:n(r,'T_MeV'))
                assert len(subset)==201
                T=[n(r,'T_MeV') for r in subset]
                for ax,field in ((axs[0,col],'mass_MeV'),(axs[0,col],'threshold_MeV'),(axs[1,col],'width_MeV')):
                    ax.plot(T,[n(r,field) for r in subset],lw=1.2,**style.plot_kwargs())
                root=next(r for r in roots if r['meson']==meson and abs(n(r,'xi')-xi)<1e-9)
                # The marker uses a directly solved Mott point, including its own frozen threshold mass.
                axs[0,col].plot([n(root,'T_Mott_MeV')],[n(root,'threshold_MeV')],
                    mec='white',mew=.45,ms=5.3,zorder=5,**mott_style.plot_kwargs())
            for row in range(2):
                ax=axs[row,col]
                ax.text(.97,.97,f'({chr(97+row*2+col)})'+(' Pion' if col==0 else ' Kaon'),
                    transform=ax.transAxes,ha='right',va='top',fontsize=11,fontweight='normal')
                ax.set_xlim(100,280);ax.xaxis.set_major_locator(FixedLocator([100,150,200,250]))
                ax.set_ylim((0,1000) if row==0 else (-30,650))
                ax.yaxis.set_major_locator(FixedLocator([0,400,800] if row==0 else [0,300,600]))
                configure_axis_ticks(ax,profile)
        axs[0,0].set_ylabel('Mass (MeV)',labelpad=7);axs[1,0].set_ylabel('Width (MeV)',labelpad=7)
        fig.align_ylabels()
        fig.supxlabel(r'$T$ (MeV)',x=.56,y=.012,fontsize=13)
        handles=[Line2D([],[],color=COLORS[i],ls=style,lw=1.4) for i,style in enumerate(('-','--','-.'))]
        axs[1,0].legend(handles,[r'$-0.3$',r'$0$',r'$+0.3$'],title=r'$\xi$',loc='upper left',frameon=False,
            fontsize=11,title_fontsize=13,handlelength=1.55,handletextpad=.35,labelspacing=.10,borderpad=.05,borderaxespad=.35)
        return fig

def transport_inputs(a,b):
    groups={**panels.validate_rows(rows(a),'mode_a'),**panels.validate_rows(rows(b),'mode_b')}
    gaps={('mode_a','muB900.0','alpha1.0'):[(-.003,.003)],
          ('mode_b','T120.0','muB900.0'):[(-.13,-.12)]}
    return panels.TransportInputs(groups,gaps,{'mode_a':a,'mode_b':b})

def render_transport(kind,data,profile):
    if kind=='fixed_T':
        fig,specs,placements=panels.render_fixed_T(data,profile)
        fig.axes[5].yaxis.set_major_formatter(panels.numeric_formatter(2))
        panels.capture_ticks(fig.axes[5],specs[5])
        return fig,specs,placements
    name='figure1_relaxation_times_comparison' if kind=='relaxation' else 'figure2_transport_coefficients_comparison'
    fig,specs,placements=panels.render_composite(name,data,profile)
    if kind=='transport':
        # Explicitly preserve the linear axes of the reviewed viscosity/conductivity composite.
        for ax,spec in zip(fig.axes,specs):
            ax.set_yscale('linear');ax.relim();ax.margins(y=.07);ax.autoscale_view(scalex=False)
            ax.yaxis.set_major_locator(MaxNLocator(nbins=4,min_n_ticks=3,steps=[1,2,5,10]))
            ax.yaxis.set_major_formatter(ScalarFormatter(useOffset=False))
            spec.update(axis_scale='linear',axis_scale_reason='reviewed linear transport-ratio panels')
            configure_axis_ticks(ax,profile);panels.capture_ticks(ax,spec)
        first=fig.axes[0];lo,hi=first.get_ylim();first.set_ylim(min(lo,.05),hi)
        first.axhline(1/(4*math.pi),color='#666666',ls=':',lw=.8)
        first.text(.51,1/(4*math.pi),r'$1/(4\pi)$',transform=first.get_yaxis_transform(),fontsize=11,va='bottom',
                   bbox=dict(facecolor='white',edgecolor='none',pad=.3))
        # Recreate shared keys after the data-derived axes changed.
        for legend in panels.visible_legends(fig):legend.remove()
        fig.subplots_adjust(top=.94)
        fig.align_ylabels()
        placements=panels.place_legends(fig,specs,profile,hosts=(6,2))
        legends=panels.visible_legends(fig)
        for placement in placements:
            anchor=(.06,1.) if placement['role']=='endpoints' else (.96,1.)
            legends[placement['legend_index']].set_bbox_to_anchor(anchor)
            placement.update(anchor_axes=list(anchor),
                selection_reason='inset the shared key to separate it from adjacent tick labels')
        panels.capture_ticks(first,specs[0])
    return fig,specs,placements


def series_from_panels(specs):
    output=[]
    for spec in specs:
        for curve in spec['series']:
            output.append(dict(curve,series_id=curve['curve_id'],style_ids=[curve['series_id']],state='computed_native_series',
                support_rule='computed source rows, split only at the declared first-order pair',
                mask_rule='none'))
    return output


def spectral_metadata(source,mott):
    data,roots=rows(source),rows(mott)
    series=[];specs=[]
    for panel,meson,fields in (('a','pi',('mass_MeV','threshold_MeV')),
                             ('b','K',('mass_MeV','threshold_MeV')),
                             ('c','pi',('width_MeV',)),('d','K',('width_MeV',))):
        for xi in SPECTRAL_XI:
            selected=[i+2 for i,r in enumerate(data) if r['meson']==meson and abs(n(r,'xi')-xi)<1e-9]
            for field in fields:
                series.append(dict(series_id=f'{panel}.{meson}.{xi}.{field}',style_ids=[f'spectrum.{xi:g}'],
                    state='computed_native_series',
                    source_csv=panels.display_path(source),source_column=field,source_rows=selected,point_count=len(selected),
                    panel=panel,meson=meson,xi=xi,support_rule='all 201 frozen temperatures in the input scan',
                    mask_rule='viewport displays 100 to 280 MeV without changing source vertices'))
            if panel in ('a','b'):
                selected_root=[i+2 for i,r in enumerate(roots) if r['meson']==meson and abs(n(r,'xi')-xi)<1e-9]
                series.append(dict(series_id=f'{panel}.{meson}.{xi}.direct_mott',style_ids=[f'mott_root.{xi:g}'],
                    state='confirmed_root',
                    source_csv=panels.display_path(mott),source_rows=selected_root,point_count=1,panel=panel,
                    support_rule='directly solved Mott root and its own threshold mass',mask_rule='none'))
        specs.append(dict(panel=panel,meson=meson,observables=list(fields),x_limits=[100,280],
            y_limits=[0,1000] if panel in ('a','b') else [-40,650],axis_scale='linear',
            labels=("pole mass", "kinematic threshold") if panel in ('a','b') else ["width"]))
    return series,specs


def signed_percent(value):
    return f'{value:+.2f}%'.replace('-', '\u2212')


def window_percentages(window, tau, weight):
    net = 100 * (n(window,'sigma_right') / n(window,'sigma_left') - 1)
    totals = dict(delta_tau_percent=sum(tau), delta_J_percent=sum(weight), sigma_change_percent=net)
    if (not all(math.isclose(value, n(window, field), abs_tol=1e-9) for field, value in totals.items())
            or not math.isclose(sum(tau) + sum(weight), net, abs_tol=1e-9)):
        raise ValueError(f"inconsistent frozen Mott window {window['left_point_id']} to {window['right_point_id']}")
    return {field: n(window, field) for field in totals}


def render_mechanism(meta,profile):
    spectra=rows(meta/'mechanism_spectrum.csv');poles=rows(meta/'mechanism_poles.csv')
    areas=rows(meta/'mechanism_thermal_areas.csv');grid=rows(meta/'mechanism_transport.csv')
    windows=rows(meta/'mott_window_summary.csv');split=rows(meta/'mott_species_decomposition.csv')
    specs=[]
    with figure_context(profile,compact=True) as context:
        fig,axs=plt.subplots(4,2,figsize=(6.75,7.95))
        context.bind(fig)
        fig.subplots_adjust(left=.14,right=.98,bottom=.065,top=.962,wspace=.27,hspace=.55)
        for col,win in enumerate(windows):
            T=n(win,'T_MeV');left_id,right_id=win['left_point_id'],win['right_point_id']
            local=sorted([r for r in grid if abs(n(r,'T_MeV')-T)<1e-7],key=lambda r:n(r,'xi'))
            ids=[r['point_id'] for r in local];xs=[n(r,'xi') for r in local]
            pirows=[next(r for r in poles if r['point_id']==identifier and r['meson']=='pi') for identifier in ids]
            top=axs[0,col]
            masses=[n(r,'mass_MeV') for r in pirows];thresholds=[n(r,'threshold_MeV') for r in pirows]
            top.plot(xs,masses,lw=1.25,ms=4.5,label=r'$M_\pi$',
                     **MECHANISM_LINES['pion_mass'].plot_kwargs())
            top.plot(xs,thresholds,lw=1.15,label=r'$M_u+M_d$',
                     **MECHANISM_LINES['pion_threshold'].plot_kwargs())
            # 居中窗口的端点不在主扫描网格上：空心中点标出这些精算点，刻度仍只落在
            # Δξ=0.01 的网格点，否则两位小数标签会把 -0.044 与 -0.040 印成同一个数。
            refined=[i for i,r in enumerate(local) if r.get('source_kind')=='refinement_window']
            for values,series in ((masses,'pion_mass'),(thresholds,'pion_threshold')):
                top.plot([xs[i] for i in refined],[values[i] for i in refined],ls='none',marker='o',ms=4.6,
                         mfc='white',mec=MECHANISM_LINES[series].color,mew=1.15,zorder=4)
            ticks=[x for x in xs if abs(x*100-round(x*100))<1e-9]
            top.set_xticks(ticks,[f'{x:.2f}'.replace('-', '\u2212') for x in ticks]);top.set_xlabel(r'$\xi$')
            top.margins(y=.07)
            top.set_title(rf'$T={T:.0f}$ MeV',pad=6,fontsize=13)
            top.yaxis.set_major_locator(MaxNLocator(4,min_n_ticks=3))
            top.set_ylabel('Mass (MeV)' if col==0 else '')
            if col==0:
                top.legend(loc='upper left',fontsize=11,frameon=False,handlelength=1.4,handletextpad=.35,labelspacing=.10)

            ax=axs[1,col]
            peak=0.;curve_max=0.
            for i,identifier in enumerate((left_id,right_id)):
                selected=sorted([r for r in spectra if r['point_id']==identifier],key=lambda r:n(r,'excess_energy_MeV'))
                xi=next(n(r,'xi') for r in grid if r['point_id']==identifier)
                ax.plot([n(r,'excess_energy_MeV') for r in selected],[n(r,'sigma_fm2') for r in selected],
                    lw=1.25,label=rf'$\xi={xi:.3f}$',
                    **MECHANISM_LINES[('sigma_left','sigma_right')[i]].plot_kwargs())
                curve_max=max(curve_max,*(n(r,'sigma_fm2') for r in selected))
                peak=max(peak,*(n(r,'sigma_fm2') for r in selected if n(r,'excess_energy_MeV')<=80))
            ax.set_yscale('log');ax.margins(y=.08);ax.set_xlim(-3,80);ax.set_xlabel('Excess energy (MeV)')
            low,high=ax.get_ylim()
            # 顶部留白：按真实峰值在对数轴上留 8% 的 span，避免阈值尖峰顶死上框线
            span=math.log10(curve_max)-math.log10(max(low,1e-30))
            ax.set_ylim(low,max(high,10**(math.log10(curve_max)+.08*span)))
            ax.tick_params(axis='y',labelsize=13)
            ax.set_ylabel(r'$\sigma_{d\bar u}$ (fm$^2$)' if col==0 else '')
            ax.legend(loc='upper right',fontsize=11,frameon=False,handlelength=1.4,handletextpad=.35,labelspacing=.10)
            # The energy-resolved thermal area is shown next to its total-rate consequence.
            ax=axs[2,col]
            positions=[0,1];bottom=[0.,0.]
            interval_names=['0–25','25–75','75–150','>150']
            # 灰度可辨：四层用大跨度明度阶梯 + 纹理，避免薄层柱段在灰阶下塌缩
            fills=['#0072b2','#f0ad4e','#bfe6d4','#595959'];hatches=['','//','','x']
            edges=['white','#8a5a1a','#4d4d4d','white']
            for j,lo in enumerate((0.,25.,75.,150.)):
                vals=[sum(n(r,'inverse_ubar_contribution') for r in areas if
                    r['point_id']==identifier and n(r,'lower_excess_MeV')==lo) for identifier in (left_id,right_id)]
                ax.bar(positions,vals,bottom=bottom,width=.48,color=fills[j],hatch=hatches[j],
                    edgecolor=edges[j],linewidth=.6,label=interval_names[j])
                bottom=[b+v for b,v in zip(bottom,vals)]
            total_line, = ax.plot(positions,[n(win,'tauinv_ubar_left'),n(win,'tauinv_ubar_right')],
                ms=4.8,lw=1.1,**MECHANISM_LINES['total_rate'].plot_kwargs())
            ax.set_xticks(positions,[rf'$\xi={n(win,"xi_left"):.3f}$',rf'$\xi={n(win,"xi_right"):.3f}$'])
            ax.set_ylim(0,1.15)
            ax.yaxis.set_major_locator(FixedLocator([0,.25,.50,.75,1.]))
            ax.set_ylabel(r'$\bar u$ collision rate (fm$^{-1}$)' if col==0 else '')
            if col==0:
                ax.legend(title='Excess energy (MeV)',loc='upper left',bbox_to_anchor=(.02,.638),
                    fontsize=11,title_fontsize=11,frameon=False,ncol=2,
                    handlelength=1.1,handletextpad=.3,labelspacing=.05,columnspacing=.55,
                    borderpad=.05,borderaxespad=.05)
            else:
                ax.legend([total_line], [r'Total $\tau_{\bar{u}}^{-1}$'], loc='upper left',
                          bbox_to_anchor=(.02,.695), fontsize=13, frameon=False,
                          handlelength=1.35, handletextpad=.35, borderpad=.05, borderaxespad=.05)
                ax.text(.05,.40,r'Bars: $d\bar u\to d\bar u$',transform=ax.transAxes,fontsize=11)

            ax=axs[3,col]
            grouped=[(r'$u+d$',('u','d')),(r'$s$',('s',)),(r'$\bar{u}+\bar{d}$',('ubar','dbar')),(r'$\bar{s}$',('sbar',))]
            all_entries=[r for r in split if abs(n(r,'T_MeV')-T)<1e-7]
            tau=[sum(n(r,'delta_tau_percent') for r in all_entries if r['species'] in ss) for _,ss in grouped]
            weight=[sum(n(r,'delta_J_percent') for r in all_entries if r['species'] in ss) for _,ss in grouped]
            percentages = window_percentages(win, tau, weight)
            ax.axhline(0,color='#888888',lw=.65)
            ax.bar([i-.14 for i in range(4)],tau,width=.27,color=COLORS[0],label=r'$\Delta_\tau$ (relaxation time)')
            ax.bar([i+.14 for i in range(4)],weight,width=.27,color='#a84800',hatch='//',edgecolor='white',linewidth=.5,label=r'$\Delta_J$ (weights)')
            ax.plot(range(4),[a+b for a,b in zip(tau,weight)],ms=4.5,**MECHANISM_LINES['net_species'].plot_kwargs())
            ax.set_xticks(range(4),[label for label,_ in grouped],fontsize=13)
            ax.set_ylabel(r'Relative change in $\sigma/T$ (%)' if col==0 else '')
            ax.yaxis.set_major_locator(FixedLocator([-2,-1,0,1,2]));ax.set_ylim(-2.6,2.5)
            ax.text(.92,.05,f'Net: {signed_percent(percentages["sigma_change_percent"])}',transform=ax.transAxes,
                ha='right',va='bottom',fontsize=11)
            ax.legend(loc='upper right',fontsize=13,frameon=False,ncol=1,handlelength=.95,
                handletextpad=.3,labelspacing=.05,columnspacing=.55,borderpad=.05,borderaxespad=.25)
            for row in range(4):
                ax=axs[row,col];configure_axis_ticks(ax,profile)
                if row==1:
                    ax.yaxis.set_minor_locator(LogLocator(base=10,subs=(2,3,4,5,6,7,8,9),numticks=100))
                ax.text(0,1.015,f'({chr(97+2*row+col)})',transform=ax.transAxes,ha='left',va='bottom',fontsize=11,fontweight='normal')
                specs.append(dict(panel=chr(97+2*row+col),T_MeV=T,point_ids=ids if row==0 else [left_id,right_id],
                    observable=('mass and threshold','elastic cross section','energy-resolved collision rate','species conductivity changes')[row],
                    x_limits=list(ax.get_xlim()),y_limits=list(ax.get_ylim()),axis_scale=ax.get_yscale()))
                if row == 3:
                    specs[-1]['window_percentages'] = percentages
                    specs[-1]['window_display'] = {field: signed_percent(value) for field, value in percentages.items()}
        fig.align_ylabels()
        return fig,specs


def mechanism_series(meta):
    series=[]
    style_ids = {'mass_MeV': ['pion_mass'], 'threshold_MeV': ['pion_threshold'],
                 'sigma_fm2': ['sigma_left','sigma_right'], 'tauinv_ubar': ['total_rate'],
                 'delta_tau_percent': ['net_species'], 'delta_J_percent': ['net_species']}
    windows=rows(meta/'mott_window_summary.csv')
    for col,window in enumerate(windows):
        T=n(window,'T_MeV')
        for offset,name,fields in ((0,'mechanism_poles.csv',('mass_MeV','threshold_MeV')),
                                  (2,'mechanism_spectrum.csv',('sigma_fm2',)),
                                  (4,'mechanism_thermal_areas.csv',('inverse_ubar_contribution',)),
                                  (4,'mechanism_transport.csv',('tauinv_ubar',)),
                                  (6,'mott_species_decomposition.csv',('delta_tau_percent','delta_J_percent'))):
            data=rows(meta/name)
            source_rows=[i+2 for i,r in enumerate(data) if abs(n(r,'T_MeV')-T)<1e-7
                         and (r.get('meson','pi')=='pi')]
            for field in fields:
                series.append(dict(series_id=f'{chr(97+offset+col)}.{name}.{field}',
                    style_ids=style_ids.get(field, []),state='computed_native_series',source_csv=panels.display_path(meta/name),source_column=field,
                    source_rows=source_rows,point_count=len(source_rows),panel=chr(97+offset+col),T_MeV=T,
                    support_rule='computed fixed-temperature local window and exact finite-difference decomposition',
                    mask_rule='selected pion records or fixed window; spectrum viewport -3 to 80 MeV includes an empty left margin',
                    aggregation_rule='species grouped as u+d,s,ubar+dbar,sbar; areas stacked by recorded energy interval'))
    return series

def render_delivery(kind, source, out, profile, prescription):
    if kind == 'spectra':
        paths = [source / 'spectra.csv', source / 'mott_temperatures.csv']
        render = lambda: render_spectra(*paths, profile)
    elif kind == 'mechanism':
        paths = [source / name for name in MECHANISM_FILES]
        render = lambda: render_mechanism(source, profile)[0]
    else:
        mode = 'mode_b' if kind == 'fixed_T' else 'mode_a'
        paths = [source / f'{mode}_grid.csv']
        gaps = {('mode_a','muB900.0','alpha1.0'):[(-.003,.003)],
                ('mode_b','T120.0','muB900.0'):[(-.13,-.12)]}
        def render():
            data = panels.TransportInputs(panels.validate_rows(rows(paths[0]), mode), gaps, {mode: paths[0]})
            return render_transport(kind, data, profile)[0]
    direct = direct_input_records(paths)
    fig = render()
    try:
        prepare_figure_fonts(fig)
        access = accessibility_record([dict(value=str(i), color=color, noncolor_encoding=style)
            for i,(color,style) in enumerate(zip(COLORS,('-', '--', '-.')))],
            backgrounds=['#ffffff'], background_scope='opaque white panel backgrounds')
        if kind == 'mechanism':
            access = accessibility_record([
                dict(value=line.series_id, color=line.color,
                     noncolor_encoding=f'labeled {line.series_id}, {line.linestyle}/{line.marker}')
                for line in MECHANISM_STYLES.styles
            ], backgrounds=['#ffffff'], background_scope='opaque white panel backgrounds')
        return deliver_figure(fig, out, profile, figure_id=f'ward_moller_{STEMS[kind]}',
                              prescription_id=prescription, direct_inputs=direct, accessibility=access)
    finally:
        plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--kind',choices=(*KINDS,'all'),required=True)
    parser.add_argument('--review-results-dir',type=Path,help='Case results directory for the frozen SOP snapshot')
    parser.add_argument('--legacy-review', action='store_true', help='Reproduce the historical PNG review workflow')
    add_vector_arguments(parser, multiple=True)
    args=parser.parse_args()
    require_paired_vector_arguments(parser, args)
    wanted = KINDS if args.kind == 'all' else (args.kind,)
    out, meta = args.out.resolve(), args.results.resolve()
    results = args.review_results_dir.resolve() if args.review_results_dir else None
    profile=load_profile('candidate_aps_v2')
    palette={**profile.data['palette'],'colors':[*COLORS,*profile.colors[3:]]}
    profile=replace(profile,data={**profile.data,'palette':palette})
    numerical=json.loads((meta/'numerical_manifest.json').read_text(encoding='utf-8'))
    if not (args.legacy_review or args.deliver_vector or results is not None):
        require_fresh_case(out)
        prescription = numerical.get('prescription_id') or numerical['calculation_sha']
        for kind in wanted:
            folder = out / STEMS[kind] if args.kind == 'all' else out
            print(render_delivery(kind, meta, folder, profile, prescription))
        return
    require_fresh_case(out, *([results] if results else []))
    accepted = {}
    if args.deliver_vector:
        if results is None:
            parser.error("vector delivery requires --review-results-dir for the new SOP snapshot")
        for path in args.acceptance:
            evidence = read_accepted_review(path, root=ROOT, generator=Path(__file__))
            asset_id = evidence.record['asset_id']
            if asset_id in accepted:
                parser.error(f'duplicate acceptance for {asset_id}')
            accepted[asset_id] = evidence
        expected = {f'ward_moller_{STEMS[kind]}' for kind in wanted}
        if set(accepted) != expected:
            parser.error('--deliver-vector requires exactly one acceptance per selected figure: ' + ', '.join(sorted(expected)))
    out.mkdir(parents=True, exist_ok=True)
    inputs=[(meta/'numerical_manifest.json','frozen numerical provenance'),(profile.path,'plot profile')]
    inputs.extend((ROOT/f'scripts/plotting/{helper}.py','plotting helper') for helper in (
        'publication_review','transport_panels','plot_style','plot_series','plot_manifest','plot_quality',
        'plot_provenance','plot_bundle','plot_accessibility','plot_delivery','review_vector_delivery','validate_plot_artifact'))
    if results is not None:
        inputs.append((write_sop_snapshot(results),'production figure SOP snapshot, LF as in Git'))
    records=[];charts=[]
    for kind in wanted:
      sources=list(inputs)
      stem = out / STEMS[kind]
      acceptance = accepted.get(f'ward_moller_{stem.name}')
      if kind=='spectra':
        source,mott=meta/'spectra.csv',meta/'mott_temperatures.csv'
        fig=render_spectra(source,mott,profile);sources.extend([(source,'computed spectral series'),(mott,'direct Mott roots')])
        axes=[dict(field='T',source_unit='MeV',display_unit='MeV',label=r'$T$ (MeV)'),
              dict(field='mass_width_threshold',source_unit='MeV',display_unit='MeV',label='Energy (MeV)'),
              dict(field='width',source_unit='MeV',display_unit='MeV',label='Width (MeV)')]
        series,specs=spectral_metadata(source,mott)
        record=export_record(fig,stem,profile,sources,numerical['calculation_sha'],acceptance=acceptance,
            description='pi/K at zero density; xi=-0.3,0,0.3; 201 computed temperatures; direct Mott roots',
            axes=axes,series=series,registry=SPECTRAL_STYLES,panel_specs=specs)
      elif kind in ('relaxation','transport','fixed_T'):
        a,b=meta/'mode_a_grid.csv',meta/'mode_b_grid.csv'
        data=transport_inputs(a,b);fig,specs,placements=render_transport(kind,data,profile)
        sources.extend([(a,'recomputed phase-referenced transport'),(b,'recomputed fixed-temperature transport')])
        axes=[dict(field='xi',source_unit='dimensionless',display_unit='dimensionless',label=r'$\xi$')]
        for observable in sorted({spec['observable'] for spec in specs}):
            axes.append(dict(field=observable,source_unit='fm' if observable.startswith('tau_') else 'dimensionless',
                display_unit='fm' if observable.startswith('tau_') else 'dimensionless',label=panels.LABELS[observable]))
        record=export_record(fig,stem,profile,sources,numerical['calculation_sha'],acceptance=acceptance,
            description='original published scan points, recomputed with Ward A, Moller flux and sphere-averaged linear B0',
            axes=axes,placements=placements,series=series_from_panels(specs),
            registry=panels.make_registry(specs[0]['mode_key'],profile),panel_specs=specs)
      else:
        fig,specs=render_mechanism(meta,profile)
        sources.extend((meta/name,'computed local Mott mechanism') for name in MECHANISM_FILES)
        axes=[dict(field=field,source_unit=unit,display_unit=unit,label=label) for field,unit,label in (
            ('xi','dimensionless',r'$\xi$'),('mass_threshold','MeV','Energy (MeV)'),
            ('excess_energy','MeV',r'$\sqrt{\hat s}-M_u-M_d$ (MeV)'),('sigma','fm2',r'$\sigma_{d\bar u}$ (fm$^2$)'),
            ('collision_rate','fm-1','Collision rate (fm$^{-1}$)'),('relative_conductivity_change','percent','Relative conductivity change (%)'))]
        record=export_record(fig,stem,profile,sources,numerical['calculation_sha'],acceptance=acceptance,
            description='two complete fixed-temperature Mott windows at muB=900 MeV; exact conductivity decomposition',
            axes=axes,panel_specs=specs,series=mechanism_series(meta),registry=MECHANISM_STYLES)
      records.append(record);charts.append(dict(name=kind,asset_id=record['asset_id']))
    manifest=out/'plot_manifest.json'
    record=records[0] if len(records)==1 else build_bundle(dict(case=out.name,charts=charts),records)
    write_manifest(manifest, record, newline="\n")
    violations=validate_manifest(manifest)
    if violations:raise ValueError('; '.join(violations))

if __name__=='__main__':main()
