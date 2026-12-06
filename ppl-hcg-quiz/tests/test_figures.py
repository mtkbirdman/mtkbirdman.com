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
    assert len(FIGURES)==22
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
