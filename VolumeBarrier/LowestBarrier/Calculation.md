# Checking the boundary and the path

Write $E=V_{\rm ref}/(M_4^2 D_{\rm ref})$, where the denominator is constant. Use the potential in the reference-potential subsection with $n_1=n_2=2/3$, $g_{\rm eff}=79966$. The code uses the same Einstein frame for every comparison. The numbers below refer to the default run. The functions named below are in [check_escape.py](check_escape.py) unless indicated otherwise.

## The region

Let $x$ consist of the seven log lengths relative to `L_REF` in [check_minimum.py](../check_minimum.py), followed by the three shears. Use a linear change of coordinates
$$
 x=x_0+A(t,v),\qquad v\in\mathbb R^9.
$$
The ten rows of [chart.txt](chart.txt) give $x_0$ and then the columns of the invertible matrix $A$. We chose the first axis along the line between numerical approximations to the minimum and saddle, and scaled transverse directions using the Hessian to make their quadratic costs comparable. The coordinate $t$ measures displacement along this axis. [Saddle.md](../survey/Saddle.md) uses log volume to locate the saddle along the path with relaxed shape. The cylinder provides a separate check of all paths.

The two numerical centers are $(0,0)$ and $(t_0,0)$, with $t_0=0.15710990235598143$. The stationary points of the full winding sum lie within $e=10^{-6}$ of the respective centers in Euclidean chart coordinates, as checked below. Write $(t_s,v_s)$ for the actual saddle.

The function `check_chart` recovers these centers using `ref(3400)` in [response.py](../response.py), which solves the stationary equations used for the operator tables. In the numerical coordinates $y$ of [model.py](../model.py), write the two solutions as $y_m,y_s$ and the change to log lengths and shears as $x=x_{\rm offset}+Ty$. We take $x_0=x(y_m)$, $t_0=(y_{m,1}-y_{s,1})/0.72$ with indices starting at one, and $A_1=T(y_s-y_m)/t_0$. The other nine columns of $A$ are the last nine of $T$. The factor 0.72 sets the scale of the axial coordinate. These choices specify the region to test. The subsequent inequalities check that the region works even after including the omitted windings.

Enclose the minimum by
$$
 -.07\le t\le t_s,\qquad |v|\le .068.
$$
Allow arbitrary $b$ and all the flat angles. In this region the function `box` bounds
$$
 \frac{79966\,UV}{8XY}-d_x d_y>0.0113.
$$
Here it takes the smallest possible numerator, largest denominator and largest absolute shears in each piece. The expression is $r_3(0)/\ell_B-d_xd_y$. Adding $16q b^2/(XYFZ)$ inside the corresponding positive flux square therefore raises it. The wall energy also increases by $32q b^2/[Z(XY)^2]$ before Weyl rescaling. This establishes the lower bounds for all $b$ once we prove them at zero. There is no boundary in a periodic angle.

## Which inequalities to check

It helps to compare energies to a constant $C$ by taking the sign of
$$
 F_C=(E-C)/P,\qquad P=\exp[-\sigma-x_X-x_Y-x_U-x_V-x_Z]>0 .
$$
Dividing out this common factor of the curvature-flux cross term improves the Taylor bounds. The threshold is always an energy in the same frame.

* **Curved side and near face.** In `walls` and `lower`, divide the full longitudinal interval through $t_0+e$ into pieces of half-width at most .0025. Use an upper bound on $E(s)$ as $C$. On the side $|v|=.068$ we get $F_C>0.00046$. On the entire near face $t=-.07$ we get $F_C>0.00089$.
* **Far face.** In `local`, at the actual saddle the function $F_{E(s)}$ and its gradient both vanish. Its rise in the transverse plane is at least $(.3735-.1465)|v-v_s|^2$ for the whole face, by the centered estimate below. Along the axis through the same point it falls by at least $(.2042-.1465)|t-t_s|^2$ for $|t-t_0|\le .06$.
* **Interior.** The analogous bound on $F_{E(m)}$ about the actual minimum is at least $(.2531-.1289)$ times squared distance. It covers the region with $|t|\le .034$, since $\sqrt{.034^2+.068^2}+2e<.078$. For the rest, repeat the piecewise lower estimate over the entire transverse ball with an upper bound on $E(m)$ as threshold. Both sides give $F_C>0.00026$.
* **Path attaining the height.** In `outwards`, join the minimum to $(0,v_s)$ by a segment and continue at fixed $v_s$ through the saddle to $t=2$, with $b=0$. The saddle estimate covers the central part. Elsewhere `upper` checks the whole strip $|v|\le e$ using a lower bound on $E(s)$ as threshold, including the short segment from the minimum. The omitted windings all lower the energy. At the endpoint even the sum of the absolute classical monomials is below 0.000103, less than $E(m)$. Now dilate all lengths equally at fixed shears. Every classical monomial decreases in magnitude, the Casimir term stays negative and the energy tends to zero. This continuation is a statement about the reference formula.

Together these comparisons force every path to lower energy to reach at least the saddle height, and exhibit one that does so with equality.

## Controlling whole regions between the centers

For local and piecewise comparisons `jets` computes the retained sum through degree four about a chosen center. Write the polynomial as
$$
 f+g\cdot z+q[z,z]+h[z,z,z]+k[z,z,z,z].
$$
Factorials are included. Polarization recovers the tensors from directional series. Flattening $h$ as a 10 by 100 matrix and $k$ as a 100 by 100 matrix gives spectral norms $N_3,N_4$ that bound multilinear contractions. There is also an absolute majorant $J$ for the sum of all higher orders on a ball of radius $R$, so their value at $z$ is bounded by $J(|z|/R)^5$.

For a longitudinal half-width $d$ and transverse radius $r$, take $R=\sqrt{d^2+r^2}$. For a lower bound absorb all orders above two into
$$
 Q=q-(N_3 R+N_4 R^2+J/R^2)I.
$$
At transverse radius $u$, the retained sum is bounded below by
$$
 f-|g_t|d+\min(0,Q_{tt})d^2
 -(|g_v|+2d|Q_{tv}|)u+\lambda_{\min}(Q_{vv})u^2.
$$
Use $u=r$ on the side and minimize the parabola on $[0,r]$ elsewhere. Subtract a bound for the omitted windings. For an upper bound, `upper` adds absolute higher orders, bounds the quadratic from above and drops the negative omitted sum.

### Taylor remainders of the retained terms

In [taylor.py](taylor.py), `exponential_term` bounds each classical exponential times shear polynomial by expanding in absolute coefficients. It does the same for the threshold term. For a winding, absorb the common exponential into all five length slopes before taking the inverse eleventh power. Here is the construction used by `winding_tail`.

Along a ray, let the scaled log-length changes be $a_i$ at the ball radius. Write $p_i$ for the squared direction cosines of the initial physical winding, including its shear. Factor out the mean change $\bar a=\sum p_i a_i$. The corresponding inverse length factor is bounded by the exponential series with argument $11|\bar a|$. The centered slopes span an interval of width at most $D=R\max_{ij}|A_i-A_j|$ for the five relevant rows. Their first moment vanishes. For orders $n\ge2$, their absolute moments are bounded by $D^n/4$ since the variance is at most $D^2/4$. Thus the centered squared-length change, before varying the shear, is majorized coefficient by coefficient by $(\exp(2D)-1-2D)/4$.

The fibre component also gets a multiple of the wall-circle component. Its coefficient is $\Delta d_w+d_w(1-\exp(a_F-a_W))$, bounded by the series $h_*=R|A_{d_w}|+|d_w|(\exp D-1)$. The extra squared-length terms are majorized by $\exp(2D)(h_*+h_*^2)$, using twice the absolute product of two direction cosines at most one. If the sum of the two majorants is $c$, the code checks $c<1$, uses the positive series for $(1-c)^{-11/2}$, multiplies by the mean exponential bound and removes degrees zero through four. The resulting absolute bounds are summed over the retained windings.

### The infinite winding tail

The cutoff $L$ applies to an auxiliary lattice with spacings $l=(158,106,1150,81,177)$ and the fixed fibre shift. It is independent of any EFT cutoff. The code checks enumeration using integer arithmetic in twelfths, including the multiplicity of 16 from folding signs. For all signs together one can tile space by staggered rectangular cells of these side lengths, with the fibre intervals translated separately in each circle layer. The count inside radius $r$ is at most
$$
 N(r)\le\frac{8\pi^2}{15\prod_i l_i}(r+|l|/2)^5 .
$$
Integrate $11N(r)r^{-12}$ from $L$ to infinity. This bounds the omitted sum of inverse eleventh powers. To convert to physical lengths, a lower bound for the ratio of physical to auxiliary norms is the smallest length ratio times $\exp[-\operatorname{arsinh}(\max|d_w|/2)]$, the smaller singular value of the shear. The functions `box` and `tail` implement these bounds, including the overall normalization and exponential weight appropriate to $E$ or $F_C$.

For derivative bounds write an omitted term as a constant times $\exp(h\cdot z)|w|^{-11}$, where $w$ is its physical winding vector. Along any unit direction, bound $|w'|/|w|$ by $K$ and $|w''|/|w|$ by $K_2$. The first derivative matrix acting on $w$ has log-length slopes on its diagonal and the additional entry $d_w'+d_w(a_W'-a_F')$. Differentiate once more for the second bound. The conservative norms in `box` give relative gradient and Hessian bounds
$$
 G=|h|+11K,\qquad G^2+11(3K^2+K_2).
$$

## Treating the true extrema, including arbitrarily close points

The step that needs care is the comparison right at the saddle. An absolute truncation error on the energy alone would leave a small gap there. We locate the full stationary points first and use their exact stationarity to compare energy differences.

1. In `local`, expand $E$ itself at each numerical center with $R=.078$. Put $H=2q$, and let $a$ be its least singular value. Bound the Hessian change from $H$ on the radius-$e$ ball by $\delta$, including all omitted terms. If the central gradient bound is $g_0$, the check is $(g_0/e+\delta)/a<1$. The map $z\mapsto z-H^{-1}\nabla E(z)$ is a contraction into the ball. Its fixed point has the same Hessian inertia as $H$. The ratios are below .37 and .43. Bound the true energy difference from the truncated central value by the omitted value bound throughout the little ball plus the retained Taylor change there.
2. For the full stationary energy $C_*$, both $F_{C_*}$ and its gradient vanish at the true point $z_*$. Expand instead around the numerical center with its numerical threshold $C$, then subtract the value and linear term at $z_*$. The threshold error contributes at most half the Hessian bound for $(C_*-C)/P$ times squared displacement. Treat omitted windings the same way.
3. For displacement $d$ from $z_*$ with $|d|\le R-e$, the quadratic contribution after subtraction is precisely $q[d,d]$. The cubic and quartic coefficients cost at most
$$
 N_3(R+3e)+N_4(R^2+4eR+6e^2)
$$
per squared displacement, by multilinearity.
4. For the higher orders use polarization. The multilinear norm of degree $n$ is at most $n^n/n!\le\exp(n)$ times its diagonal supremum. If $1.5\exp(1)r/R<1$, the largest Hessian multiplier for orders $n\ge5$ is the one at five. Thus on radius $r$ the Hessian of the remainder is bounded by $20\exp(5)J(r/R)^3/R^2$. This is `high2`. Use it in step 1 and for displacements up to .003 in step 3. For larger displacements bound the remainder value at $z_*+d$ by $J[(|d|+e)/R]^5$. Add the subtracted value bound $J(e/R)^5$ and the subtracted linear bound $5\exp(5)(J/R)(e/R)^4|d|$. Divide by $|d|^2$ using $.003\le |d|\le R-e$.

The total quadratic cost is below .1289 at the minimum and .1465 at the saddle. The signs needed above survive even after these subtractions. The full numerical margins and tail allowances are in [expected.txt](expected.txt). A small numerical allowance in the code is a precaution. These are analytic inequalities evaluated in floating point, without directed rounding.
