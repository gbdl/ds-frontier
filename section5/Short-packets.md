# How much restoring energy can a short wave lose at a source?

**For the interactions in this estimate, at least 48.7% of the leading cost remains.** Appendix C assumes at least 28% for every original-sector short packet in the full matched EFT, throughout the well and the tested profile displacements. The estimate leaves room for a further adverse correction of 20.7% of the leading cost. We do not have a uniform bound on that remainder. The added-sector assumption is separate.

**Start with the direct test.** Section 5.1 varies the allowed profiles together through total reference momentum 0.12/ℓ₁₁. A [separate leading-order comparison](cutoff/even_u/Reader.md) bounds the spread of the smallest positive curvature by 78 ppm over cutoffs from 0.01 to 0.183, in a common normalization at each cutoff’s own stationary point. The background already includes the fields of the sources. Only residual forces drive further motion. For comparable drives, a gradient cost proportional to k² suppresses each Fourier amplitude’s response as 1/k². A coherent packet can increase the field at a source without reducing its integrated gradient cost. The calculation below asks how much the interactions could subtract from that cost.

At fixed mean fields and long profiles let $u^2,v^2$ be the bulk and wall contributions to the leading positive cost of one short packet, $G=u^2+v^2$. Use nonnegative $u,v$. The quadratic cost is half the Hessian applied twice to the packet. In units $\ell_{11}=1$ the short band is $0.12<k\le E=0.36$. Summing positive weights down to zero overestimates the available coherence.

Appendix C gives the bulk estimate [(C.25)](../.paper-cache/main.pdf#page=102 "eq:eft-packet-bulk"), the modeled cost [(C.26)](../.paper-cache/main.pdf#page=102 "eq:eft-packet-estimate"), and the separate assumptions [(C.27)](../.paper-cache/main.pdf#page=102 "eq:eft-packet-floor") and [(C.28)](../.paper-cache/main.pdf#page=102 "eq:eft-added-packet-floor").

## Check the result by hand

[Classical.md](Classical.md) and [check_stiffness.py](check_stiffness.py) give bulk and wall coefficients 0.936 and 0.847 and off-diagonal magnitude 0.014. Allowing for short-wave matching gives 0.900 and 0.845 in [Physical.md](Physical.md). Here is the accounting.

| Adverse contribution | Bulk | Wall | Off-diagonal magnitude |
|---|---:|---:|---:|
| Additional allowance for induced flux | .001 | .001 | 0 |
| Pressure, low-momentum wall terms and curvature–gauge interaction | 0 | .040 | 0 |
| Local HW and OM5 examples below | .169 | 0 | 0 |
| Bulk determinant and higher loops with bulk lines | .100 + .014 | 0 | 0 |
| Higher loops with wall lines | .050 | .026 | .024 |
| Wall determinant example | .066 | .008 | .022 |

The first two rows account for the starting pair $(.899,.804)$. They are reserves. A scale estimate for the second row adds .013 for pressure, .022 for low-momentum wall effects and .0022 for curvature times field strength squared. See [Classical.md](Classical.md) for the flux extension and pressure inputs, [EFT-inputs.csv](EFT-inputs.csv) for the low-momentum wall scale and [Physical.md](Physical.md) for the curvature example. Applying these reserves to short waves is EFT judgment. The program takes the reserves as inputs.

The three loop rows sum to $(.230,.034,.046)$. The .230 is a quadratic loss, unrelated to the numerically equal force on other added neutral waves. See [Assumptions.md](Assumptions.md), “Two short legs,” and [Boundary.md](Boundary.md). The .050 rounds the illustrative .042 upward. For the last row the script evaluates [wall_recipe.py](wall_recipe.py) with both test waves at the short end and the larger peak weights .24 and .10 from [Higher.md](Higher.md). Two quadrature grids give approximately $(.06571,.00766,.02102)$. This numerical agreement checks the example. Opposite short momenta can leave the winding propagation soft, so suppression of a one-wave force cannot bound all these two-wave terms.

With adverse signs the estimate is
$$Q_{\rm est}\ge .500u^2-.120uv+.770v^2.$$
After subtracting $.487G$ the first diagonal entry is $.013$ and the determinant is $.013\times.283-.060^2=.000079>0$. For pure warp the starting magnitude is 1.484. **If** the same bulk losses apply, at least $1.484-.001-.169-.230=1.084$ remains. Eliminating a strictly negative warp block $-D$ adds $BD^{-1}B^T$ to the physical block for coupling $B$. The full EFT must preserve the warp sign and assumed magnitude too.

## One short gauge variation

For the force from the wall determinant the same recipe gives $j(p)\simeq .02397159+2.52538346p$, where $p$ is the connection peak per unit wall gradient in [classical note 3](Classical.md). The broad weight .100 would give .27651, above .200. For a single original wave packet independent of the fibre coordinates, Cauchy–Schwarz in the reference Fourier basis gives
$$p\le 1.001\,\frac{\sqrt D}{\lambda_W}\sqrt{\max_{\rm color}\sum_{.12<|k|\le .36}|k|^{-2}}<.031433.$$
The factor 1.001 covers the frame conversion. Orthogonal color components use the worst sum once. In each shifted $u,v$ slot bound the cumulative count in an $x,y$ disk of radius $r$ by $1+2r(a+b)+\pi r^2ab$, where $a=X/(2\pi)$ and $b=Y/(2\pi)$. This follows by bounding each one-dimensional sum by its peak plus its integral. Use upper lengths and 64 equal momentum bins. Weight each cumulative upper count by the drop in inverse squared momentum from one lower bin edge to the next, ending with weight zero. The first count includes even the modes below .12. All multipliers are nonnegative.

For example, let $U$ be unitary adjoint transport and $a$ the component of the connection variation along the unit tangent to a path. With the wall trace $\mathrm{tr}=\mathrm{Tr}_{248}/30$, Cauchy–Schwarz gives
$$\frac{|\mathrm{Tr}_{248}(U a)|}{248}\le\sqrt{\frac{30}{248}}\,\sqrt{\mathrm{tr}(a^\dagger a)}.$$
The color factor is already included as .348 in the recipe. With other matrices inserted along the path we need the corresponding weighted norm estimate. A cancellation in the background trace alone does not give it.

With .032 the modeled slope is .104784, leaving about .095 for other terms. This requires the path and color contractions to allow the single-field peak in this normalization and the omitted forces to fit in the remainder throughout the region. The two-probe calculation above retains .100.

## Why coherent waves fit inside the local estimate

Use the covering-space lengths in [extra_mode_inputs.py](extra_mode_inputs.py), where `gaps()` checks the length ranges. For original neutral momenta the large $x,y$ indices form a shifted rectangular lattice at fixed $u,v,z$ indices. Here lower-case coordinate names are distinct from the packet sizes above. For the half-period source array, summing the squared amplitude over the 32 translates kills cross terms with different parities. Within each parity class Cauchy–Schwarz bounds the squared sum by the number of waves times the sum of squares. Thus take the **largest** count over classes.

For each signed triple $n$ of fixed parity in the remaining lengths $L=(U,V,Z)$, set $r^2=E^2-\sum_i(2\pi n_i/L_i)^2$. Omit negative values. In the large directions a single parity lattice has cell area $16\pi^2/(XY)$. Cells centered in the allowed disk lie within radius $r+\delta$, where $\delta=2\pi\sqrt{X^{-2}+Y^{-2}}$. This works for any shift. Multiplying by 32 and dividing by the five-volume gives the coherent density bound
$$d\le\frac{2}{\pi UVZ}\max_{\rm parity}\sum_n(r+\delta)^2<3.56\,10^{-6}.$$
Use $X\ge1492000,Y\ge7648$ and split each of $[175,199],[115,132],[187,209]$ into fifths. Use upper lengths in the radii and lower lengths in the volume.

For the wall, fix tangential momentum and a parity of normal index. If $m$ is the largest allowed absolute index, the squared total momentum of index $n=-m,-m+2,\ldots,m$ is at most $y_n=E^2-(2\pi/Z)^2(m^2-n^2)$. Weighted Cauchy–Schwarz allows the sum of the weights. Maximize separately over $m$ and quarter-unit intervals of $Z$, increasing $Z$ in $y_n$ and decreasing it in the prefactor. With $P=(2\pi)^3d/2$, the four bulk losses are

| Interaction | Upper estimate in the model | Use |
|---|---|---:|
| HW cubic half-phase | $(4/Z)1.70(\pi/4)\sum y_n$ | .023 |
| HW seventh and higher | $(4/Z)1.70(128)\sum y_n^3/(1-4y_n)$ | .083 |
| Regular OM5 incident flux | $P(10)(5.30)$ | .024 |
| OM5 tide and higher derivatives | $P(24)E^2(8)(1.70)/(1-4E^2)$ | .039 |

The seventh term alone is below .044 and already included. The monopole is matched. The coefficients 10, 24 and 128 follow the examples in [Physical.md](Physical.md). The denominators assume each extra derivative pair costs at most $(k/.50)^2$. Translating the scalar weights to tensor interactions assumes the indicated polarization contractions, including the factor 8 in the tide, and regular incident fields. Varying coefficients, additional normal derivatives and exceptional scattering require separate control.

## How the gradient factors are checked

The four norm slots in `bianchi_rows()` of [check_stiffness.py](check_stiffness.py) are $x=(U/\sqrt2,R/2,T/2,Z/2)$, using that function’s field notation. Put $a=.1473$, $b=.00255$, $Y=T+.078U$, $S=(R+.3062U+bY+aZ)/(1-ab)$ and $J=Y+aS$. The example uses
$$A=S^2+Z^2+Y^2+2aSJ,\qquad C=U^2/2+A/4+J^2/9.$$
The matrices of these forms in $x$ have nonnegative entries. For any positive vector $w$, the largest eigenvalue of such a symmetric matrix $M$ is at most $\max_i(Mw)_i/w_i$, by rescaling the coordinates and bounding the row sums. For $A,C$ use respectively $(100,400,250,255)$ and $(200,265,425,100)$. The bounds are below 5.201 and 1.664. This verifies the factors 5.30 and 1.70 **given these contractions**. Identifying them with upper envelopes of the incident flux and joint metric–flux response is a modeling input.

Run `python3 -B check_short_packets.py` with NumPy and SciPy. The source sums, matrix comparisons and three sensitivity checks use rational arithmetic with outward bounds on square roots and $\pi$. Only the wall determinant quadrature uses floating point for a test. The quoted fractions apply to the stated model and common reference norms.
