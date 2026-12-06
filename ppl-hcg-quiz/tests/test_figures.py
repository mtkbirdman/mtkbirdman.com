from pathlib import Path
import sys
import subprocess
import numpy as np
from PIL import Image
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'tools/figures'))
from standard_atmosphere import atmosphere


def test_atmosphere():
    t,p,rho=atmosphere(np.array([0,11000,20000,84852]))
    np.testing.assert_allclose(t[:3],[288.15,216.65,216.65],rtol=0,atol=1e-8)
    assert abs(p[0]-101325)<1e-6 and abs(rho[0]-1.225)<1e-4 and np.all(np.diff(p)<0)


def test_reconstruction(tmp_path):
    subprocess.run([sys.executable,str(ROOT/'tools/figures/generate.py'),'--output',str(tmp_path)],check=True)
    names={p.stem for p in (ROOT/'explanation-fig').glob('*.png')}
    assert names<={p.stem for p in tmp_path.glob('*.png')}
    for name in names:
        with Image.open(tmp_path/f'{name}.png') as im:im.verify()
        assert (tmp_path/f'{name}.svg').stat().st_size>100
