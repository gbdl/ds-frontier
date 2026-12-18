# A cancellation on the localized profile that can be checked on paper

**Question.** A square of the wall curvature alone changes the barrier by $-0.00267$ per unit coefficient on the localized starting fields. How much of this could disappear when the curvature and flux terms are evaluated together?

**Choice of an explicit test.** We use the bosonic four-derivative term of the ten-dimensional dual STZ action in [Chang, Sezgin and Tanii, eqs. (5.8)–(5.9)](https://arxiv.org/abs/2209.03981). In their brane frame the two-derivative scalar multiplying the dilaton factor is proportional to $\mathcal R+2|\widetilde H|^2$. The vacuum HW normal constraint reads $\mathcal R+|H|^2/2=0$ in a classical collar with zero extrinsic curvature and tangential flux. This motivates testing $\widetilde H=\sigma H/2$, $H=\iota_{+\hat z}G_4$, $\sigma=\pm1$. We define the test in one fixed orthonormal frame including the Lorentz Chern–Simons density below. Both relative signs are given so there is no inference of a physical sign from the scalar constraint. Changing orientation consistently is a convention and cannot change an observable. These are two insertions relative to the *same* background and frame.

For clarity, here is exactly the density used. All indices are in the wall, $J_{ab}=H_{aij}H_b{}^{ij}/2$, $L_{abcd}=H_{abm}H_{cd}{}^m$, and $\mathcal R_{abcd}$ is the Levi–Civita curvature.
$$
\begin{aligned}
O_{\rm even}={}&2\mathcal R_{abcd}^2-4\mathcal R_{ab}^2-2\mathcal R_{ab}J^{ab}
                   -2|DH|^2+\tfrac1{12}L_{abcd}L^{acbd},\\
O_{\rm odd}={}&\tfrac14(dH)_{abcd}L^{abcd}-4H^{abc}\omega^L_{abc},\\
\omega^L_{abc}={}&\mathrm{tr}\left(\tfrac12\omega_{[a}\mathcal R_{bc]}-\tfrac13\omega_{[a}\omega_b\omega_{c]}\right).
\end{aligned}
$$
The trace here is a matrix trace on tangent vector indices, with antisymmetrization of weight one. This is the connection representative of the Lorentz descent term, including the choice of integration by parts. The code evaluates $O_{\rm even}+\sigma O_{\rm odd}$. Multiplication by $-8$ of the order-$\alpha'$ bracket of (5.8), substitution of $\widetilde H$, and integrating the Laplacian by parts give these coefficients with the descent term written as in (5.9). For a transverse traceless metric wave $\mathcal R_{abcd}^2$ and $4\mathcal R_{ab}^2$ agree at quadratic order. Thus $2\mathcal R_{abcd}^2-4\mathcal R_{ab}^2$ has the same flat matrix element as one $\mathcal R_{abcd}^2$. This fixes the unit in comparing the two calculations.

## Exact check on the pure array

Switch off the twist, applied fluxes and wall gauge field in this part only. Let $K>0$ be any smooth periodic function of the four tangent coordinates transverse to the plane. The ten-dimensional wall has metric $K^{2/3}ds_4^2+K^{-1/3}ds_6^2$ with flat reference factors. On the wall $H=K^{-1/3}*_4 dK$ up to an overall sign. No small-$K-1$ expansion or harmonicity on the wall is needed. $H$ lies entirely in four directions, so its contraction with the four-form part of $L$ vanishes (the three-form there is simple). The indicated spin connection on the base is that of a conformally flat Cartesian frame and the fibre connection along base directions vanishes. Inserting $\omega_i{}^{ab}=(\delta_i^a\partial_b\log K-\delta_i^b\partial_a\log K)/3$ in the coordinate-frame CS form gives zero after antisymmetrization. Both odd terms vanish.

Put $f=\log K$, $g=\partial f$, $P=\partial\partial f$, $u=g^2$, $d=\mathrm{tr}\,P$, $v=g^TPg$. Substituting the metric and the three-form gives, **including the measure**,

$$
 \sqrt{|\gamma|}\,O_{\rm even}
 = e^{-f}\left[-\tfrac23(d^2-|P|^2)+\tfrac{16}9du-\tfrac{10}9u^2+\tfrac{14}9v\right]
 = \partial_i\left[e^{-f}\left(-\tfrac23(g_i d-P_{ij}g_j)+\tfrac{10}9g_i u\right)\right].
$$

For the first equality one can use the following intermediate formulas. Strip $K^{-2/3}$ from each two-derivative tensor in an orthonormal frame. Set
$A=-P/3+gg^t/9-\mathbf1 u/18$, $T=P/6-5gg^t/36+\mathbf1 u/18$.
Then the squared Riemann norm after stripping is
$8|A|^2+4(\mathrm{tr}A)^2+24|T|^2+60u^2/6^4$.
The two Ricci blocks are $2A+\mathbf1\,\mathrm{tr}A+6T$ and
$\mathbf1_6(\mathrm{tr}T-5u/36)$.
$J=\mathbf1_4 u-gg^t$ on the base. The stripped $|DH|^2$ is
$|P-2gg^t/3+\mathbf1 u/3|^2$, and $L_{abcd}L^{acbd}=6u^2$ with the powers stripped. The second equality follows by the product rule. On a periodic wall there is no boundary of this integral. The sources are displaced from the wall, so $K$ is smooth even when its gradients vary rapidly. The integral vanishes separately at each endpoint. For a noncompact check one must keep the surface term.

## Restore the actual starting fields used in the direct calculation

We compute the orthonormal connection including the nil twist, restore all applied components of $H$, and integrate with the same periodic array used in the other wall entries. The Poisson array uses the rectangular approximation. Its source is at distance $Z/4$ in the covering coordinate. Transverse shears in the kernel and external curvature are omitted, and the gauge stress has not been used to change the starting metric. The table uses one coefficient on the displayed combination with the common $-1/(4\kappa_{11}^2)$.

| Density | $U(m)/B_0$ | $U(s)/B_0$ | $S$ |
|---|---:|---:|---:|
|Even|$3.13289\,10^{-9}$|$3.95911\,10^{-10}$|$-2.73698\,10^{-9}$|
|Even + odd|$2.82095\,10^{-9}$|$3.63561\,10^{-10}$|$-2.45738\,10^{-9}$|
|Even − odd|$3.44484\,10^{-9}$|$4.28261\,10^{-10}$|$-3.01657\,10^{-9}$|

[dual_test.py](dual_test.py) builds the connection and both terms. The two quadrature orders are in [order 10](dual-2200-10.log) and [order 12](dual-2200-12.log). The pure result at order 12 has magnitude below $6\,10^{-17}$ at both endpoints, in barrier units. The exact zero follows from the divergence.

## How much of this is the physical HW calculation?

The two-point check and the integral above can be verified without answering the matching question. The STZ action is a ten-dimensional supersymmetric action with its own fields, differential constraints and field-redefinition freedom. The pulled-back dual seven-form must be closed in its domain of validity. On the starting fields $\nabla^a H_{aij}$ is small but does not vanish identically. In particular a density written using $H\omega^L$ on those fields is frame dependent without the completion. We specified the frame to define a numerical test. [Moss, eqs. (30)–(45) and (58)](https://arxiv.org/abs/0810.1662) gives both an HW curvature action and a modified boundary value of the three-form. His expansion orders the flux separately. Replacing the entire boundary problem by a torsionful curvature square, or importing a field redefinition from the closed ten-dimensional theory and dropping the boundary terms, would not be justified.

To turn the last column into a prediction, derive the chosen representative with its boundary condition at fixed flux and include the terms produced in the leading action. Equivalently match enough on-shell wall amplitudes and implement that matching on the localized fields. Include the already matched reflection contribution only once. A direct classical value and a change in a winding determinant are distinct contributions of the same interaction. The divergence identity is a check specifically on this local density and the restricted paired profile. It is not an identity for arbitrary fluctuations.
