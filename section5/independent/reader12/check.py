"""Reproduce the four rounded numbers and test the available margin.
Use python-flint==0.9.0. No manuscript software or outputs are imported.
"""
import sys
from pathlib import Path
from runpy import run_path
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'all12'))
run_path(str(root/'all12'/'run.py'))
from envelopes import slabs,B
from forces import force
from curvature import hessian
import charged

for n in (64,128):
    for z in slabs(n):
        f,p,_=force(z)
        h,w=hessian(z,B('6e-7'),True)
        scale=1000*z['unit'].sqrt()
        assert f*scale<B('.075') and p*scale<B('.01484')
        assert h>B('.268') and w>B('2.99')
fall=B('.075')**2/(2*B('.268'))
rise=B('.01484')**2/(2*B('2.99'))
assert fall<B('.0105') and rise<B('.000037')
print('Rounded four-number test. Fall, rise in local ppm',float(fall),float(rise))

# Diagnostic only. No EFT couplings are supplied or inferred.
# Keep the same all-even Cartan background family. Allow larger shifts.
for z in slabs():
    assert hessian(z,B('6e-6'),True)[0]>B('.200')
    assert hessian(z,B('6e-6'),False)[0]>B('.080')
print('Classical physical curvature still positive at 10 times the test radius.')
for s in ['3.49e-7','6.98e-7']:
    caps=[charged.check(z,B(s))[0] for z in slabs()]
    if s=='3.49e-7': assert all(a>B('.056') for a in caps)
    else: assert any(a<B('-.035') for a in caps)
    print('Uniform displacement cap',s,'smallest magnetic wall lower estimate',
          min(map(float,caps)))
print('The last negative estimate is inconclusive. It is not a negative eigenvalue.')
