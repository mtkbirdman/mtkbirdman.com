from pathlib import Path
import sys
import subprocess
import numpy as np
from PIL import Image
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'tools/figures'))
from standard_atmosphere import atmosphere
from aerodynamics import separation_profile, boundary_layer
from common import configure, plt
from generate import FIGURES


def test_atmosphere():
    t,p,rho=atmosphere(np.array([0,11000,20000,84852]))
    np.testing.assert_allclose(t[:3],[288.15,216.65,216.65],rtol=0,atol=1e-8)
    assert abs(p[0]-101325)<1e-6 and abs(rho[0]-1.225)<1e-4 and np.all(np.diff(p)<0)


def test_reconstruction(tmp_path):
    subprocess.run([sys.executable,str(ROOT/'tools/figures/generate.py'),'--output',str(tmp_path)],check=True)
    names={p.stem for p in (ROOT/'explanation-fig').glob('*.png')}
    assert len(FIGURES)==31
    assert names<=set(FIGURES)
    assert {p.stem for p in tmp_path.glob('*.png')}==set(FIGURES)
    assert {p.stem for p in tmp_path.glob('*.svg')}==set(FIGURES)
    names=set(FIGURES)
    for name in names:
        with Image.open(tmp_path/f'{name}.png') as im:im.verify()
        assert (tmp_path/f'{name}.svg').stat().st_size>100


def test_boundary_layer_physics():
    configure()
    fig=boundary_layer()
    lam,turb=fig.axes[0].lines[:2]
    ul,yl=lam.get_data();ut,yt=turb.get_data()
    assert ul[0]==ut[0]==0
    assert np.interp(.99,ut,yt)>np.interp(.99,ul,yl)>0
    assert (ut[1]-ut[0])/(yt[1]-yt[0])>(ul[1]-ul[0])/(yl[1]-yl[0])>0
    plt.close(fig)
    for a in (.8,.3,0,-1.55):
        assert separation_profile(0,a)==0
        assert np.isclose(separation_profile(1,a),1)
        eps=1e-7
        assert np.isclose(separation_profile(eps,a)/eps,a,atol=1e-6)
    assert separation_profile(.09,-1.55)<0


def test_altimeter_correction():
    from flight_instruments import altimeter_correction, altimeter_setting_error
    import pytest
    cases=[((29.92,29.82,900,0),{},(100,1000,1000)),
           ((29.82,29.92,900,0),{},(-100,800,800)),
           ((29.92,29.92,900,300),{},(0,900,600)),
           ((30.02,29.82,1500,500),{},(200,1700,1200)),
           ((1013,1009,900,300),{'pressure_unit':'hPa'},(120,1020,720)),
           ((1013,1014,900,0),{'pressure_unit':'hPa','feet_per_pressure_unit':27},(-27,873,873)),
           ((29.92,29.92,500,500),{},(0,500,0)),
           ((29.92,29.91,1000,-100),{},(10,1010,1110))]
    configure()
    for args,kwargs,want in cases:
        np.testing.assert_allclose(altimeter_correction(*args,**kwargs),want,atol=1e-8)
        fig=altimeter_setting_error(*args,**kwargs)
        fig.canvas.draw();plt.close(fig)
    for kwargs in ({'pressure_unit':'Pa'},{'feet_per_pressure_unit':0},{'qnh':float('nan')},{'setting':0}):
        with pytest.raises(ValueError):altimeter_setting_error(**kwargs)
    with pytest.raises(ValueError):altimeter_setting_error(ground_elevation_ft=2000)


def test_incidence_geometry():
    from aerodynamics import incidence_and_aoa
    configure()
    for i,alpha in [(12,30),(5,15)]:
        fig=incidence_and_aoa(i,alpha)
        for line,angle in zip(fig.axes[0].lines[:3],[0,-i,alpha-i]):
            x,y=line.get_data(); np.testing.assert_allclose(y,x*np.tan(np.deg2rad(angle)),atol=1e-12)
        for line,want in zip(fig.axes[0].lines[3:5],[i,alpha]):
            x,y=line.get_data(); a=np.unwrap(np.arctan2(y,x));assert np.isclose(np.rad2deg(a[-1]-a[0]),want)
        plt.close(fig)


def test_ballast_polar_scaling():
    from flight_mechanics import water_ballast_polar
    configure()
    for ratio in (1.44,1.21):
        fig=water_ballast_polar(ratio)
        ax=fig.axes[0]; v,w=ax.lines[0].get_data(); vh,wh=ax.lines[3].get_data()
        np.testing.assert_allclose(vh,np.sqrt(ratio)*v);np.testing.assert_allclose(wh,np.sqrt(ratio)*w)
        # Squares mark the best-glide points; the same tangent slope applies to both.
        x,y=ax.lines[2].get_data();xh,yh=ax.lines[5].get_data();np.testing.assert_allclose(y/x,yh/xh)
        plt.close(fig)


def test_published_output_guard():
    result=subprocess.run([sys.executable,str(ROOT/'tools/figures/generate.py'),'--output',str(ROOT/'explanation-fig'),'--figure','altimeter-setting-error'],capture_output=True,text=True)
    assert result.returncode!=0 and 'protected' in result.stderr
