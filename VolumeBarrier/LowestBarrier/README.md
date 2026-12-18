# The lowest barrier in the reference potential

Fix the flux integers of §4 and use the four-dimensional Einstein-frame potential in that section. Let $m$ be the minimum, and $s$ the saddle toward larger volume in §5.6. How low can we keep the maximum energy along a continuous path from $m$ to lower energy?

Allow the path $\gamma$ and its endpoint to vary, subject only to $\gamma(0)=m$ and $V_{\rm ref}(\gamma(1))<V_{\rm ref}(m)$. We find
$$
 \inf_\gamma\max_t [V_{\rm ref}(\gamma(t))-V_{\rm ref}(m)]
 =V_{\rm ref}(s)-V_{\rm ref}(m)
 \simeq 1.0155\,V_{\rm ref}(m).
$$
A path attaining this value can continue to infinite volume. The volume at the saddle is about 2.1945 times its value at the minimum. The result identifies the height and the saddle. Many paths can have this same maximum.

**Scope.** We allow all seven lengths, three shears and the wall field $b$ to vary together. The periodic angles are flat in this potential. The exact flux amplitude has already been minimized at every point. Restoring that square cannot lower the barrier, and one can keep the square zero along the path. This comparison concerns the specified function $V_{\rm ref}$ on a fixed flux branch. It does not determine the tunneling action, compare transitions that change flux, or extend the estimates for the relaxed EFT beyond their stated neighborhood. A new interaction changes the function and can change the lowest barrier.

## Why this answers the question for all directions

Enclose the minimum in a region whose far face passes through the saddle. Check three facts.

1. Throughout the region, the potential is at least its value at the minimum. Any continuous path to lower energy must therefore cross the boundary.
2. On the entire boundary the potential is at least its value at the saddle. On the far face it attains this value at the saddle.
3. A path through the saddle reaches lower energy without ever exceeding the saddle energy.

The first two steps give a lower bound on every path, including ones that turn in field space. The third attains it. We give a path made of straight segments in the log lengths and shears. This argument requires no search for more distant stationary points.

## Which fields move?

| Field | X | Y | U | V | F | W | Z |
|---|---:|---:|---:|---:|---:|---:|---:|
| Length at the saddle divided by length at the minimum | 1.298 | 1.107 | 1.100 | 1.073 | 1.062 | 1.129 | 1.078 |
| Initial change in log length per unit log volume, allowing shape to minimize | .332 | .126 | .120 | .094 | .076 | .159 | .093 |

The second row describes the tangent to the locally minimized path at the minimum. For the Hessian $H$ there and log-volume gradient $v$, minimize the quadratic energy at $v^T\delta\phi=1$. This gives $H^{-1}v/(v^TH^{-1}v)$ in the nonflat variables. The three initial shear derivatives are about $(-6.1\times10^{-8},-3.9\times10^{-6},1.69\times10^{-4})$. We can take $b=0$ throughout.

The smallest nonzero eigenvalue of the coordinate Hessian tabulated in §4 is along $b$. That is a local, coordinate-dependent curvature. A mass comparison would also use the kinetic metric. The energy barrier defined above is independent of the field coordinates.

## Reproduce the comparison

From the parent `VolumeBarrier` folder run `python3 -B LowestBarrier/check_escape.py` with NumPy and SciPy, leaving assertions on. Compare with [expected.txt](expected.txt). The code bounds the variation throughout each region by Taylor expansion and includes a bound on the tail of the winding sum. It evaluates the resulting inequalities in ordinary floating point. We have no interval certificate for roundoff.

Run `python3 -B LowestBarrier/check_escape.py --cross-check` to repeat with transverse radius .066, finer subdivisions and longer winding lists. See [cross-check.txt](cross-check.txt).

The default numerical enclosures, rounded outward, are
$$
 1.015479 < B_0/V_{\rm ref}(m) < 1.015536,
 \qquad 2.194481 < {\rm vol}_7(s)/{\rm vol}_7(m) < 2.194526 .
$$

[The calculation](Calculation.md) gives the regions, inequalities and corresponding Python functions. The code uses the same [reference potential](../check_minimum.py) and [stationary point calculation](../response.py) as the rest of this supplement. It retains all the flux terms of §4, with $n_1=n_2=2/3$ and $g_{\rm eff}=79966$. The [Taylor expansions](taylor.py) use the method of the finite well calculation in §5.3. The [coordinate file](chart.txt) specifies the cylinder.
