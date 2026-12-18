"""Appendix C toy action. Exact for the two chosen Fourier amplitudes."""

import numpy as np

# x in [0, 2 pi). delta chi = (a cos(x), b sin(x)).
# delta e = (lambda a + b) cos(x). Illustrative dimensionless fields.
x = 2 * np.pi * np.arange(256) / 256
K = 1 + 0.08 * np.cos(x)
e = 0.03 * np.cos(x)
coupling = np.array([0.6, 1.0])
# E-E(0) = J dot (a,b) + (a,b)^T Q (a,b). H=2Q.
J = coupling * np.mean(e * np.cos(x) / (2 * K))
gradient = np.diag([0.5 * np.mean(np.sin(x) ** 2), 0])
square = np.outer(coupling, coupling)
Q = gradient + square * np.mean(np.cos(x) ** 2 / (4 * K))
C = gradient + square * np.mean(np.cos(x) ** 2 / 4)
shift = -np.linalg.solve(2 * Q, J)
exact = -J @ shift / 2


# Same variation, bounded force and stiffness relative to C.
def estimate(C):
    transform = np.linalg.inv(np.linalg.cholesky(C))
    force = np.linalg.norm(transform @ J)
    stiffness = np.linalg.eigvalsh(transform @ Q @ transform.T)[0]
    return force**2 / (4 * stiffness)


bound = estimate(C)
np.testing.assert_allclose(estimate(100 * C), bound)
assert exact > 0 and exact <= bound + 1e-14
print(f"Exact energy drop J H^-1 J/2 = {exact:.8g}")
print(f"Using force and stiffness bounds gives at most {bound:.8g}.")
print("Multiplying the reference cost by 100 gives the same bound.")
