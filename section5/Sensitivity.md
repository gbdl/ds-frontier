# How much can the response estimates change?

Appendix C uses separate estimates for the cost of exciting short waves, the kinetic energy of physical modes and the displacement caused by residual forces. Each test below varies one specified set of inputs. Their margins apply separately. No common percentage tolerance on all EFT inputs follows.

Run `python3 -B check_sensitivity.py` from this directory. The [script](check_sensitivity.py) needs only the Python standard library. It checks the matrix inequalities by completing squares with rational arithmetic. The decimals in the comparisons are the stated EFT estimates. Exact arithmetic checks their consequences without determining the underlying couplings.

## Lowering the short-wave restoring costs by 5%

Use the two physical matrices and the two sign-reversed warp matrices in [Additional-modes.md, §8.2](Additional-modes.md). Multiply the assumed short-wave lower bounds $0.28$, $0.765/1.82$ and $0.890/1.64$ by $0.95$, including the corresponding warp bounds. Hold the remaining entries, mixing losses and residual forces fixed. The displacement and inverse-response inputs used in the energy estimate stay fixed as well.

Keep the long and short contributions separate. The following coefficients give a lower bound on the quadratic cost before the mixing losses of §8.3. Each multiplies the squared norm in its band.

| Sector | Long | Short |
|---|---:|---:|
| Original | 0.1346 | 0.09133 |
| Added | 0.101 | 0.10357 |

For each sector, subtract its long coefficient from both long diagonal entries in the physical matrix and its short coefficient from both short entries. Subtract the same pair from the two warp diagonals. All four differences are positive definite. The warp sign reversal cancels physical–warp cross terms in the symmetric part of the Jacobian.

Let $v$ give the four nonnegative sizes of the profile velocity along the continuation of §8.4. Use the order long original, long added, short original, short added. Each size includes the physical and warp components. Subtract the estimated losses $L,B,H$ of §8.3 in these same bands. Cauchy–Schwarz bounds the sum of physical and warp products by the product of their combined sizes. The remaining quadratic cost is bounded below by $v^T Qv$ with

$$
Q=\operatorname{diag}(0.1346,0.101,0.09133,0.10357)
-\begin{pmatrix}L&B\\B&H\end{pmatrix}
=\begin{pmatrix}
0.1196&-0.0175&-0.015&-0.0175\\
-0.0175&0.079&-0.0175&-0.021\\
-0.015&-0.0175&0.06933&-0.020\\
-0.0175&-0.021&-0.020&0.06557
\end{pmatrix}.
$$

The script checks $Q\succ0.023 I$ and $Q\succ P/31.2$ for the added-sector projector $P=\operatorname{diag}(0,1,0,1)$. The applied force acts only on these two components, with norm at most $J=\sqrt{0.23^2+0.71^2}$. Pair the differentiated stationarity equations with the velocity. The factor of two converts the quadratic cost to a Hessian.

$$
2v^TQv\le J\|Pv\|\le J\sqrt{31.2\,v^TQv},
\qquad
\|v\|\le\frac{J}{2}\sqrt{\frac{31.2}{0.023}}<13.744.
$$

The continuation parameter runs from zero to one. Integrating the speed bound keeps the displacement inside radius 14 in units of $10^{-6}\sqrt D$. This check assumes the reduced packet costs hold uniformly on that region.

## Increasing kinetic losses by 10%

Use the [kinetic estimates](Additional-modes.md) on the constrained physical velocities. Let $T=T_{\rm long}+T_{\rm short}>0$, $x=\sqrt{T_{\rm long}/T}$ and $y=\sqrt{T_{\rm short}/T}$. Keep the trace allowance $0.12$ fixed. The trace inequality gives $|d|/\sqrt{2T}\le ax+b$ with $a=\sqrt{7/25}$ and $b=(27/25)0.12$. Increase both direct losses, the mixing and the short projection uncertainty by 10%. The kinetic energy divided by $T$ is bounded below by

$$
1-(ax+b)^2-1.10\left(0.16x^2+2(0.31)xy+(0.43+0.14)y^2\right).
$$

Using $2abx\le0.1x^2+a^2b^2/0.1$ and $x^2+y^2=1$ gives the lower comparison

$$
\begin{pmatrix}0.380174592&-0.341\\-0.341&0.309174592\end{pmatrix}
\succ 0.00183 I .
$$

Thus the kinetic form stays positive in this test, conditional on the trace and projection estimates.

## Increasing the driven displacement

Use the rounded short-wave slopes and the full long-wave displacement limits of [the joint sensitivity calculation](check_joint_estimates.py). Let $s$ multiply the interaction slopes and the interaction parts of the averaged bulk couplings. Let $r$ multiply the estimated displacement. With classical terms fixed, the resulting short-wave bounds are

$$
\begin{aligned}
u &\le \frac{r}{0.90}\left[\frac{0.20+5.806s}{2}
+(0.100+0.074s)6.70+(0.014+0.014s)1.60+0.014(0.85)\right],\\
w &\le \frac{r}{0.845}\left[\frac{0.07+0.529s}{2}
+0.0035(6.70)+0.037(1.60)+0.014(7.00)\right].
\end{aligned}
$$

The table gives the right-hand sides in units of $10^{-3}\sqrt D$, before reserving $0.014$ for the additional neutral motion.

| Interaction scale $s$ | Displacement factor $r$ | Bulk bound | Wall bound |
|---:|---:|---:|---:|
| 1.00 | 1.340 | 6.291300 | 0.761421 |
| 1.10 | 1.360 | 6.902181 | 0.815356 |
| 1.10 | 1.474 | 7.480747 | 0.883702 |

The first two rows fit within the tested radii of $7.00$ and $0.85$ even with the reserve. In the last row $r=1.10\times1.34$. Both upper estimates exceed their respective radii even before the reserve. This sufficient comparison therefore leaves containment unresolved for that choice. It gives no lower bound on the actual displacement and supplies no evidence of a negative mode.
