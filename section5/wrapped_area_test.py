"""Twist four: joint static cost of changing internal volume and wrapped OM5 area.
Requires NumPy, SciPy and the accompanying check_minimum.py. Optional first
argument is the directory containing that module. No manuscript writes.
"""
from pathlib import Path
import sys
import numpy as np
sys.dont_write_bytecode=True
sys.path.insert(0,sys.argv[1] if len(sys.argv)>1 else str(Path(__file__).resolve().parent))
import check_minimum as c

# Order X,Y,U,V,F,W,Z (logs), three shears, b. The oriented
# (t,s) area is FW even at finite shear. P maps to log volume, log area.
P=np.zeros((2,11))
P[0,:7]=1
P[1,4:6]=1
r=[]
for limit in (3000.,3800.):
    j=c.images(limit); x=c.fit(j)
    V,dV=c.value_gradient(x,j)
    H=c.hessian(x,j)/V
    assert V>0 and np.linalg.eigvalsh(H)[0]>0
    # Minimize u.H.u / 2 subject to P u = y. The result is y.R.y / 2.
    A=np.linalg.solve(H,P.T)
    R=np.linalg.inv(P@A)
    # Cross-check by changing basis to (log volume,log area,9 residuals).
    from scipy.linalg import null_space
    Q=np.column_stack((np.linalg.pinv(P),null_space(P)))
    M=np.einsum("ia,ij,jb->ab",Q,H,Q)
    np.testing.assert_allclose(R,M[:2,:2]-M[:2,2:]@np.linalg.solve(M[2:,2:],M[2:,:2]),rtol=1e-7)
    r.append(R)
    print('cutoff',limit,'min full normalized Hessian eigenvalue',np.linalg.eigvalsh(H)[0])
    print('relaxed Hessian divided by Vmin in log volume, log area:\n',R)
    print('eigenvalues',np.linalg.eigvalsh(R),'det',np.linalg.det(R))
    # In the orthonormal eigenbasis of this static matrix, c_i is the
    # component of the log-area covector along eigenvector i.
    eigenvalues,vectors=np.linalg.eigh(H)
    coeff=P[1] @ vectors
    inverse=np.sum(coeff**2/eigenvalues)
    curvature=R[1,1]-R[1,0]*R[0,1]/R[0,0]
    np.testing.assert_allclose(inverse*curvature,1.,rtol=1e-8,atol=0)
    if limit==3800.:
        assert format(inverse,'.4g')=='0.003251' and round(curvature)==308
    print('sum of c_i squared / lambda_i for log(FW)',inverse)
    print('area curvature after also relaxing volume:',curvature)
    print('log volume shift per unit log area:', -R[0,1]/R[0,0])
np.testing.assert_allclose(r[0],r[1],rtol=.002)
