"""Three classical norm estimates used in parts 4 and 5. See Inputs.md.
Included automatically in check_stiffness.py. No field profiles to download.
"""
import sys
from pathlib import Path
from math import pi, sqrt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_warp_overlap as geometry


def fourier_bound(periods, cutoff, shifts):
    """Upper sum of 1/|p|^2 on the transverse cover, with the zero mode removed."""
    kx, ky, ku, kv, kz = 2 * pi / np.array(periods)
    # The u,v,z labels fix the transverse momentum floor c. For c>0,
    # the x,y lattice may be shifted by the mean metric shears.
    def label(k, shift):
        n = int(np.ceil(cutoff / k + abs(shift)))
        return (np.arange(-n, n+1) + shift) * k

    u = label(ku, shifts[0])
    v = label(kv, shifts[1])
    z = label(kz, 0)
    c = np.sqrt(u[:, None, None]**2 + v[None, :, None]**2 + z[None, None, :]**2)
    c = c[(c > 0) & (c <= cutoff)]
    # Peak plus integral in each of x,y. See Inputs.md for the disk integral.
    upper = np.sum(1/c**2 + 2*(1/kx + 1/ky)*np.arccos(c/cutoff)/c
                   + (2*pi/(kx*ky))*np.log(cutoff/c))
    if shifts == (0, 0):
        # c=0. Here x,y are unshifted. Sum the pure x modes, then each
        # nonzero y row with all x (including arbitrarily large x).
        q = ky * np.arange(1, int(cutoff / ky) + 1)
        upper += pi**2 / (3*kx**2) + 2*np.sum(1/q**2 + pi/(kx*q))
    return sqrt(upper)


def run(axes):
    periods = geometry.geometry_bounds(axes)[0]
    peak = max(fourier_bound(periods, .36, (i/3, j/3))
               for i in (-1, 0, 1) for j in (-1, 0, 1))
    # For the mean-zero periodic bulk field, each nonzero normal harmonic
    # contributes at most (Z/(2*pi*n))^2 to the trace sum.
    log_Z_over_X = np.eye(10)[6] - np.eye(10)[0]
    ratio = geometry.L0[6] / geometry.L0[0] * np.exp(
        geometry.offsets(axes, log_Z_over_X)[1])
    wall_mean = pi * ratio / sqrt(3)
    wall_rms = sqrt(1 + wall_mean**2)
    frame = sqrt(3*(5-3)/5 + 1*(6-1)/6)
    print("[Calculated here] Three classical norm inputs. See Inputs.md.")
    print(f"Fourier peak per rms gradient through 0.36 <= {peak:.2f} (use 2170000).")
    print(f"Wall mean and rms in gap units <= {wall_mean:.9f}, {wall_rms:.9f} (use 0.00030, 1.002).")
    print(f"Frame eigenvalue sum per Frobenius norm <= {frame:.6f} (use 1.47).")
    assert peak < 2.17e6 and wall_mean < .00030 and wall_rms < 1.002 and frame < 1.47


if __name__ == "__main__":
    run(geometry.neighborhood_axes(geometry.winding_list()))
