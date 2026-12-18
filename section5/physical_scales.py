"""Physical scales at the homogeneous minimum, in ell_11 units.

Run python3 physical_scales.py from the supplement. Optional arguments
give the directory containing check_minimum.py and the winding cutoff.
The seven length masses hold the three metric shears and the wall
amplitude fixed. The gravitino result estimates the geometric scale.
The paper explains the quotient projections and physical approximations.
"""
import sys
from pathlib import Path
import numpy as np
from scipy.linalg import eigh

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parent))
import check_minimum as c

j = c.images(float(sys.argv[2]) if len(sys.argv) > 2 else 3800.)
p = c.fit(j)
X, Y, U, V, F, W, Z = L = c.L_REF * np.exp(p[:7])
M4 = np.sqrt(np.prod(L) / 16 * 2 / (2*np.pi)**8)
v = c.value_gradient(p, j)[0]
# Undo the fixed reference Weyl factor. Choose reference volume = Vol(min).
inner = v * c.D_REF * np.exp(sum(p[:7]))
H = np.sqrt(inner / 3)
k = 2*np.pi/X
a = 4*F/(X*Y)

# Map log-length variations at fixed (alpha,beta,gamma) to the coordinates
# of check_minimum. E.g. d_x=(3 alpha-1/2) U/X. At the stationary point
# the term with a second derivative of this change of variables vanishes.
T = np.eye(11)[:, :7]
for d, base, fibre in [(7,0,2), (8,1,3), (9,5,4)]:
    T[d] = p[d]*(T[fibre]-T[base])
J = T.T @ c.hessian(p, j) @ T / v
G = np.eye(7) + np.ones((7,7))/2
m = np.sqrt(eigh(3*J, G, eigvals_only=True))

print('M4, H, H/M4, V/M4^4:', M4, H, H/M4, 3*(H/M4)**2)
print('k_x, k_x/M4, k_x/H, first spin-2:', k, k/M4, k/H, 2*k)
print('a, R4, R7, Nil sectional curvatures:', a, 12*H**2, -a*a/2, a*a/4*np.array([-3,1,1]))
print('OM5 |pole radial second derivative| at r=16:', 12*np.pi/16**5)
print('Seven length mass estimates / H:', m)

# See §4.4. Select the smallest odd (t,s) momentum. A nonzero
# u, v or z momentum would already cost at least k_other. Thus any
# better pair must obey both component bounds used in this finite search.
gamma = -5/6 + W/F*p[9]
tau = 2*np.pi
k_other = tau/max(U,V,Z)
nt_max = int(np.ceil(F*k_other/tau))
pairs = []
for nt in range(-nt_max, nt_max+1):
    center = gamma*nt
    radius = W*k_other/tau
    for ns in range(int(np.floor(center-radius)), int(np.ceil(center+radius))+1):
        if (nt+ns)%2:
            pairs.append((tau*np.hypot(nt/F, (ns-center)/W), nt, ns))
ks, nt, ns = min(pairs)
assert ks < k_other and (nt,ns) in ((5,-4),(-5,4))
landau = tau*abs(c.N_T*nt)/(X*Y)
print('gamma, odd momentum pair, geometric scale, lowest Landau addition to k^2:',
      gamma,(nt,ns),ks,landau)
print('Geometric scale / M4, / k_x, / H:',ks/M4,ks/k,ks/H)
print('1 / (ell_11 M4), Lambda / M4^2:',1/M4,3*(H/M4)**2)

# Replace the detuning square by the magnetic energy. The first five
# entries of tree are bulk terms. Its final entry is the wall energy.
ell_B = 8*c.Q/(U*V*F*Z)
dx, dy, dw, b = p[7:]
Gxy = c.Q*(c.G_EFF + 16*b**2)/(X*Y*F*Z)-ell_B*dx*dy
Gnorm = np.sqrt(ell_B**2 + 4*c.D_REF*sum(c.tree(p)[1:-1]))
# Cross-check by adding the orthonormal components in quadrature.
components = [ell_B, ell_B*dx, ell_B*dy, ell_B*dw,
              c.Q*c.N1/(X*V*W*Z)-ell_B*dw*dx,
              c.Q*c.N2/(Y*U*W*Z)+ell_B*dw*dy, Gxy]
np.testing.assert_allclose(Gnorm, np.linalg.norm(components), rtol=1e-12)
print('ell_B, xy component, homogeneous flux norm, wall factor:',
      ell_B,Gxy,Gnorm,tau/(X*U))
print('OM5 radial slope magnitude at r=16:',3*np.pi/16**4)

# Compare the printed scales and the restricted length mass estimates
# at their stated precision when using the standard winding cutoff.
if len(sys.argv) <= 2 or float(sys.argv[2]) == 3800.:
    for value, printed in [(1/M4,5.19e-8), (H/M4,4.84e-18),
            (3*(H/M4)**2,7.02e-35), (k/M4,1.94e-13), (ks/M4,1.44e-9),
            (ks,.0277), (Gnorm,3.58e-7), (tau/(X*U),2.02e-8)]:
        assert float(format(value,'.3g')) == printed, (value, printed)
    np.testing.assert_allclose(m, [9.55,49,78,89,133,149,7.67e3],rtol=.01)
    print('Scale comparisons passed.')
