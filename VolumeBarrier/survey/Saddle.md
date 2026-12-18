# Where is the barrier in the homogeneous potential?

Start at the homogeneous minimum. Increase the log of the seven-volume by $t=\log(V_7/V_{7,\min})$. At each fixed $t$, minimize locally over the six independent length ratios and the three shears, continuing from the preceding minimum. The exact flux component is minimized as in the reference potential. The wall variable stays at $b=0$, with positive curvature. Any spectator flat angle is held fixed.

The resulting potential reaches its nearby maximum at **$t=0.7859521$**, or **$V_7/V_{7,\min}=2.1944953$**. This is the saddle used in the operator tables. At that point the fixed-volume curvature matrix is positive and the curvature along the relaxed volume path is negative. At the image cutoff 2200 used in the tables the coordinates are as follows. Lengths are full periods in $\ell_{11}$ units.

| Field | Minimum | Saddle |
|---|---:|---:|
| $X$ | 1,682,356.44 | 2,183,657.89 |
| $Y$ | 8,276.376 | 9,160.277 |
| $U$ | 185.307 | 203.885 |
| $V$ | 122.617 | 131.602 |
| $F$ | 1,243.522 | 1,320.971 |
| $W$ | 93.237 | 105.302 |
| $Z$ | 196.492 | 211.860 |
| $d_x$ | $8.83046\times10^{-8}$ | $4.96815\times10^{-8}$ |
| $d_y$ | $9.94630\times10^{-6}$ | $7.18998\times10^{-6}$ |
| $d_w$ | $-6.03952\times10^{-4}$ | $-4.78693\times10^{-4}$ |
| $b$ | 0 | 0 |

The potential at the saddle is $2.01547\,V_{\min}$, so the height above the minimum is $1.01547\,V_{\min}$. Following this branch locates the saddle. The [comparison over all paths](../LowestBarrier/Calculation.md) shows why it gives the lowest barrier in the reference potential at fixed flux. That calculation also bounds the contribution of the omitted windings.

In the paper's radial convention, $X,Y$ scale as $\rho^{5/2}$ and the other five lengths as $\rho$, hence $V_7\propto\rho^{10}$ at fixed barred volume. Using volume to label the relaxed path gives $\rho_s/\rho_m=1.08177$. If instead we scale the minimum along the specified ray holding the barred lengths and shears fixed, its maximum occurs at $\rho/\rho_m=1.09289$ ($V_7/V_{7,\min}=2.43079$), and its barrier is 3.05 times as high. The shapes have nonzero forces at that constrained maximum.

From the supplement root run `python3 -B survey/saddle_location.py` and compare with [the numerical output](saddle_location.log). It checks the sign of the slope at 39 interior samples and two points beyond the saddle, the fixed-volume curvatures at all the samples, and coincidence with the independently located full stationary point. Changing the image cutoff from 1450 to 2200 changes the saddle volume ratio from 2.19439 to 2.19450.
