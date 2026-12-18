"""The accepted thermal plot uses backgrounds, not charge-ratio masks."""
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.analysis.relaxtime import plot_q0_thermal_background as bg


@pytest.fixture(scope="module")
def source():
    if not (bg.RUN / "points").is_dir():
        pytest.skip("full archive required for thermal plot checks")
    rows, inputs = bg.inputs()
    assert len(inputs)==6 and len(rows)==100
    return rows


def test_chemical_potentials_and_preserved_background(source):
    points = bg.background_rows(source)
    assert len(points)==88
    for path in bg.base.PROFILES:
        selected = [r for r in points if r["profile_name"]==path]
        assert len(selected)==44
        assert selected[0]["E_GeV"]==2.35
        assert selected[-1]["E_GeV"]==200.
        for r in selected:
            assert r["mu_pi_plus_MeV"]==r["muQ_MeV"] < 0
            assert r["mu_K_plus_MeV"]==r["muQ_MeV"]+r["muS_MeV"] > 0
    gap, = [r for r in points if not r["paired_ratio_passed"]]
    assert (gap["profile_name"],gap["E_GeV"])==("andronic2018",17.27)
    assert gap["T_MeV"]==pytest.approx(154.69237307915904)
    assert gap["mu_pi_plus_MeV"]==pytest.approx(-6.417,abs=.001)
    assert gap["mu_K_plus_MeV"]==pytest.approx(50.479,abs=.001)


@pytest.mark.parametrize("key,replacement", [("muQ_MeV","NaN"),("muS_MeV","inf"),
                                             ("background_residual","0.001")])
def test_reject_bad_background_even_at_ratio_failure(source,key,replacement):
    changed = [dict(r,**{key:replacement}) if r["paired_passed"]=="false" else r for r in source]
    with pytest.raises(ValueError,match="bad background"):
        bg.background_rows(changed)


def test_plotted_coordinates_preserve_signed_units(source):
    values=bg.background_rows(source)
    fig,_=bg.figure_one(values)
    try:
        assert len(fig.axes)==4
        assert list(fig.get_size_inches())==pytest.approx([6.75,5.4])
        for ax,key in zip(fig.axes,["T_MeV","muB_MeV","mu_pi_plus_MeV","mu_K_plus_MeV"]):
            assert ax.get_xscale()=="log"
            assert ax.get_xlim()==pytest.approx((2.08,240.))
            assert "(MeV)" in ax.get_ylabel()
            by_id={line.get_gid():line for line in ax.lines if line.get_gid()}
            assert set(by_id)==set(bg.base.PROFILES)
            for name,line in by_id.items():
                selected=[r for r in values if r["profile_name"]==name]
                assert list(line.get_xdata())==[r["E_GeV"] for r in selected]
                assert list(line.get_ydata())==[r[key] for r in selected]
        tag, = [t for t in fig.axes[2].texts if t.get_text()=="(c)"]
        assert tag.get_position()==(.94,.2)
    finally:
        bg.plt.close(fig)
