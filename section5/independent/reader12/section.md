# Stability of the localized profiles

At each point in the homogeneous well, let the internal fields and the wall gauge field readjust, imposing the warp constraint as they move. Do the retained scalar fields have a local minimum there? How much can the energy change?

> **Result.** At fixed homogeneous fields the constrained potential has a local minimum in the retained physical profiles. Relative to the localized starting configuration at the same homogeneous fields,
>
> $$-0.0105 < \Delta E < 0.000037\quad\text{ppm}.$$
>
> One ppm is one millionth of the magnitude of the Einstein-frame Casimir energy at that point in the well. Physical angles that leave all field strengths unchanged remain flat.

## What is held fixed?

The mean parameters $\phi$ are seven lengths, three shears and a wall Wilson amplitude $b$. The well extends from $-0.13$ to $0.18$ along the soft metric direction, with a ball of radius $0.050$ in the nine rescaled transverse directions and $|b|\le0.35$. We test whole slices of this region, including the interiors between numerical endpoints.

The potential contains the two-derivative bulk and wall terms, localized charge and tension and the homogeneous Casimir term. The last term is constant during each profile variation. Charge and tension have the same regulated distribution. The flux periods and the gauge bundle are fixed.

## What is free to move?

The profiles $\chi$ include the metric, three-form and wall connection, and an exact flux amplitude that can vary at fixed periods. The independent warp variation is $p$. Both start at zero, measured **from the matched localized fields**. The near field of each source is already present. In this family the external metric multiplier is proportional to $K^{-1/3}e^{-\mathrm{tr}(d)/2}(1+p)$, with $K$ setting the base conformal scale and $d$ the log strain of the two fibres. Thus even at $p=0$ the external metric follows the internal variation.

We keep the modes selected by a common proper momentum $0.12/\ell_{11}$ in the **reference geometry**. The wave list stays fixed as the lengths change. The cutoff applies to the independent variations. It does not truncate the near field or select modes by their interacting four-dimensional masses.

---
# Where does the force come from?

For a unit change of the fields, the first derivative of the energy is the slope in that direction. The largest absolute slope bounds the length of the entire force vector, also called the tadpole.

## Differentiate before summing modes

The action contains a transverse square with argument $Y_4+\star_5 dK$. The matched field obeys $Y_{4*}=-\star_5 dK_*$. A square that starts at zero has **zero first derivative**, even where its individual terms are large. Its second derivative still contributes a positive restoring force.

Two square arguments remain nonzero. One measures the residual mismatch of the flux with a fibre leg and the nilmanifold curvature. The other measures wall gauge curvature. The integrated metric divergence and the explicit warp-gradient terms have zero first derivative at the starting fields.

For either remaining square write its contribution to the numerator as $\langle (1+p)^2 |U|^2/K\rangle/4$. Brackets denote a volume average in the bulk or on the wall. At the start, $U=gB$, a constant tensor $B$ times a fitted function $g$. Differentiation gives
$$\frac14\left\langle 2\frac{g}{K}B\cdot\delta U - |B|^2\frac{g^2}{K^2}\delta K +2|B|^2\frac{g^2}{K}\delta p\right\rangle.$$
Add both contributions and vary the Einstein normalization. If the potential is proportional to $N/I^2$, then $I_*=1$ gives $\delta N-2N_*\delta I$. A wall variation changes the bulk flux through the boundary condition. We include that variation in $\delta U$.

## Why is the total slope small?

The constant part of a bulk coefficient integrates to zero against a mean-zero wave. For example, writing $j=g/K$ gives
$$|\langle j\,\delta U\rangle|\le |\langle\delta U\rangle|+\|j-1\|_2\,\|\delta U\|_2.$$
The fit $g$ follows the large, slowly varying part of $K$. The Poisson equation for the localized sources bounds the mismatch $\|j-1\|_2$. The gradient of the test field bounds the second. We keep the first term, including bulk waves with nonzero average **on the wall**. This inequality holds for a superposition of arbitrarily many retained waves.

---
# How far can the fields move?

Only fields invariant under the relevant half-period shifts, with zero fibre momentum and wall components in the two commuting generators, can feel a force. Both wall components are allowed to move at nonzero $b$. First find the stationary point in this family.

## Four numbers suffice for the energy comparison

| Variation | Initial force at most | Hessian bound |
|:---|---:|---:|
| Physical profiles $\chi$ | $0.075$ | $F_{\chi\chi}\ge 0.268$ |
| Independent warp $p$ | $0.01484$ | $-F_{pp}\ge 2.99$ |

Here $F$ is energy in local ppm. Sizes are measured by gradients and flux variations, as specified in the verification notes. The curvature bounds hold **throughout the displacement**, in every direction of the indicated family.

For each square, the second derivative of $\|S\|^2/4$ is $(\|S'\|^2+\langle S,S''\rangle)/2$. On each transverse wave the derivative terms in $S'$ are orthogonal or occupy separate squares. Their squared norms give the leading positive gradient cost. Subtract bounds on the residual pairings, curvature and normalization terms, and the change of these estimates as the fields move. The warp gradient has the opposite sign.

The mixed derivatives cancel in the symmetric derivative of $(F_\chi,-F_p)$. The restoring bounds make this vector point outward on the test sphere. It therefore has a zero inside. The displacement there is below $3.49\times10^{-7}$ in unscaled gradient units, inside the tested radius $6\times10^{-7}$.

## Compare two paths to the same stationary point

At $(\chi_*,p_*)$ the energy is locally minimized in $\chi$ and maximized in $p$. Hence
$$F(\chi_*,0)\le F(\chi_*,p_*)\le F(0,p_*).$$
A force $J$ and restoring curvature $\kappa$ allow an excursion of at most $\max_{s\ge0}(Js-\kappa s^2/2)=J^2/(2\kappa)$. Subtract $F(0,0)$ and bound the two ends separately.
$$-\frac{0.075^2}{2(0.268)}\le\Delta E\le\frac{0.01484^2}{2(2.99)}.$$
The two ends give the interval at the start of this note. No separate assumption about small warp mixing enters.

---
# Could a mode with zero force be unstable?

Yes. A vanishing slope alone says nothing about the curvature. We therefore test all remaining physical fluctuations **at the displaced fields**.

## Neutral modes, including fibre momentum

Fibre momentum and half-period translation signs separate the neutral modes into groups. Terms between different groups vanish by symmetry. Within a group we allow arbitrary mixing. For the remaining neutral groups take the sizes of the metric gradient, bulk flux variation and wall curl, respectively. In the units defined below under “Units and field definitions”, their quadratic cost is bounded below by
$$\begin{pmatrix}0.269&-0.093&-0.000008\\-0.093&0.964&-0.000005\\-0.000008&-0.000005&0.598\end{pmatrix}.$$
The diagonal entries are positive costs after subtracting possible losses. The other entries bound adverse cross terms. A heat-kernel sum bounds how strongly waves can add at a source. In each row the diagonal exceeds the sum of the other magnitudes by more than $0.175$.

The metric step already changes the external metric with its internal trace. The remaining warp Hessian is negative. Solving the linearized constraint gives
$$H_{\rm phys}=F_{\chi\chi}+F_{\chi p}(-F_{pp})^{-1}F_{p\chi}.$$
The second term is positive semidefinite. This is why the lower comparison survives imposing the constraint.

## Charged wall modes

The potentially unstable magnetic polarization is odd under a quotient glide. Its two lowest orbital wavefunctions are even. Both products are projected out. This family has zero charge under the generator coupled to $b$. For the other charged families, either a half-integral fibre offset stays at least $0.15$ from zero or an independent momentum gap survives. Include the magnetic spin, displacement of both connections and the induced bulk flux.

In the common profile units, the Hessian floors are **0.117** for the first family including odd horizontal waves, **0.043** for the other neutral modes, **0.027** for the exceptional wall family and **0.39** for the other wall generators. The electric scalar dual adds a positive square. These bounds concern potential curvature. Canonical masses also require the kinetic metric.

---
# What would establish the EFT bound?

The calculation so far uses the specified OM5 charge and tension and the Hořava–Witten wall action. It assigns no numerical error to unknown scattering amplitudes. Ordinary source response and suppressed higher-derivative couplings are physical assumptions when applying the model. To establish a quantitative EFT result we need upper bounds on **their variations**, including the forces they exert.

## Keep the same test, change its inputs

First put the shorter waves $y$ on a regular stationary branch at each choice of the longer waves $x=(\chi,p)$. Call the resulting energy $G(x)=F(x,y_*(x))$, now including the specified corrections. Differentiating $F_y=0$ gives
$$G_x=F_x,\qquad G_{xx}=F_{xx}-F_{xy}F_{yy}^{-1}F_{yx}.$$
All derivatives on the right are evaluated at the shifted short fields. Even the initial long-wave slope can change. The second term requires bounds on short-wave response and mixing. With short warp variables included, it can have either sign.

Recompute the force, physical curvature and reversed warp curvature in the **same units and over the full corrected displacement**. Include mixing that breaks any classical selection rule. Test that the solution is inside the region of validity. If several groups move, let $j$ bound their forces and $A$ bound their Hessian on the vector of group sizes. For positive $A$ the decrease is bounded by $j^T A^{-1}j/2$. Apply the analogous test to the reversed warp for the increase.

## Scope of the classical comparison

The $27$ ppm target concerns the **additional** change from relaxing the longer waves after short-wave stationarity. The shorter waves’ initial adjustment and the separately budgeted low four-dimensional momentum loops must each be counted once. The classical interval alone cannot establish the EFT target.

The two calculations also use different norms. Appendix C measures some bulk variations by their linearized squares. Here we use individual gradients and fluxes. Substituting its numerical losses without a conversion would give no valid bound.

One sensitivity test identifies a bottleneck. Enlarging the allowed Cartan displacement from $3.49\times10^{-7}$ to twice that value makes the present magnetic-wall lower estimate inconclusive. The test changes an error bound only. A sharper bound on the local wall response will be important if the corrected displacement grows.

---
# How to reproduce the check

The short numerical check uses interval arithmetic. It evaluates the inequalities over 64 closed intervals of the soft direction, then repeats with 128. Each interval includes the full transverse ball and Wilson range. The length of a single positive winding orbit suffices for a lower bound on the local Casimir magnitude. No Appendix C force, stiffness or response numbers enter.

## Run from the extracted verification package

```sh
python3 -m pip install python-flint==0.9.0
python3 reader12/check.py
python3 even_u/symbol.py
python3 bound062/identities.py
```

The first command after installation checks the forces, all four profile sectors, the exact magnetic projection and the energy interval. It ends with the separate displacement sensitivity test. The other two programs check the principal derivative identities exactly and test the gravitational second variation by quadrature. The interval assertions verify the numerical consequences of the analytic inequalities. The derivations are part of the verification.

## Units and field definitions

Write $k=2\pi/X$ and let $D$ be the local Casimir magnitude before the common Einstein rescaling. One displacement unit is $10^{-3}\sqrt D/k$ in the dimensionless gradient norm. The energy is measured in $10^{-6}$ times the local Einstein-frame Casimir magnitude. Thus only one factor $10^3 k/\sqrt D$ converts the slope of $N/I^2$ to the table’s force. The Hessian needs no further conversion.

In the moving family, sum squared gradients divided by $k^2$, counting the two log metric strains twice, and include the exact flux in flux units. In the neutral three-by-three test use the metric, flux and wall norms divided by $\sqrt8,2,2$. The comparison bounds a quadratic coefficient before dividing by $I^2$. Since $I<1.001$, the neutral Hessian exceeds $2(0.175)/(8\cdot1.001^2)>0.043$. The wall test uses the fitted covariant gradient.

The source prescription uses identical translated, normalized densities for charge and tension. At the reference geometry each is radial in a ball of radius $7$ to $16\,\ell_{11}$, with peak at most $63/8$ times the uniform density.

The whole-well check keeps the means fixed and requires no assumption of convexity in the mean directions throughout the well.
