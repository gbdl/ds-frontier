# Which low-dimension interactions are we testing?

For a complete rebuild from this directory run `python -B ../rebuild_tables.py ../../new-integrals`. Use a new destination. The [package guide](../README.md) gives the individual commands. Generate both screens before checking or rendering the operator tables. If the first stationary solve stalls, the code retries with a numerical Hessian and checks the same gradient tolerance.

An interaction can matter in two ways. Put all its fields equal to their background values and it changes the classical potential. Let two of its fields fluctuate and it can also change the propagation of a wave that goes around the compact space. The lowest derivative order that survives need not be the same in the two calculations.

For a quick numerical comparison see [the paper section](../paper-section/main.tex). [The wall calculation](Wall-combination.md) derives the cancellation. [Flat amplitudes](Amplitudes.md) gives the reasoning about which coefficients can vary independently. All calculations in this folder use the same two extrema. The master manuscript is separate.

For the connection to the main text see [the lower-order derivation](../LowerOrders.md) and [the executable check](../check_lower_orders.py).

## 1. The quantity and normalization

Let $m,s$ be the minimum and the neighboring index-one volume saddle found in the leading potential, in seven lengths and three shears at $b=0$, with the exact flux component minimized. $B_0=V_0(s)-V_0(m)=0.0010224403\,M_4^2D_{\rm ref}$. Use the same flux integers. For each named density set

$$\Delta S_{\rm Lor}=-\frac{c\ell_{11}^{d+9-D}}{4\kappa_{11}^2}
 \int_D\sqrt{-g}\,\mathcal O_d,\qquad
 S_{\mathcal O}=\frac{U(s)-U(m)}{B_0},\qquad \frac{\Delta B}{B_0}=c S_{\mathcal O}+O(c^2).$$

Here $U$ is the potential insertion per $c$. The derivative from moving either endpoint vanishes by stationarity of $V_0$ in the fields varied. Profile and loop corrections are inserted on the stated starting fields. Stationarity in the homogeneous variables does not turn this prescription into an exact derivative of the full localized solution. The [comparison over all paths](../LowestBarrier/Calculation.md) applies to the reference potential at fixed flux. With an insertion we follow that same saddle. The operator estimates below do not by themselves establish the lowest barrier or Hessian positivity for the corrected potential.

$D=11,10,6$ in the bulk, at the HW wall and on a frozen plane. $d$ counts inverse lengths. $D_a,G,H,\mathcal K$ count one and curvature and $F$ count two. $\mathcal K$ denotes extrinsic curvature. All form norms include $1/p!$. An explicitly indexed contraction has exactly the factors displayed. In the numerical code $\ell_{11}=1$. No extra factor for a loop is assigned to a Wilson coefficient. A number taken from a known amplitude is labelled when its coefficient is already included.

There are three distinct levels of information.

* A **matched amplitude** has already been fixed or assumed as an input. Its entry gives a sensitivity if it were changed, or a specified contribution with the matched value.
* An **on-shell amplitude allowed by the linear Ward identities** is a possible change in measurable scattering. Further matching, or nonlinear supersymmetry, can still fix its coefficient.
* A **background contraction** is a well-defined evaluation in the displayed variables. Symmetry can tie it to other terms. Only the sum with the appropriate coefficients, flux data, boundary terms and diagrams is physical. Several rows overlap.

## 2. Classification by fields, dimension and observable

| Sector | Lower orders | First terms to examine | What fixes or limits the answer |
|---|---|---|---|
| Smooth 11D bulk, metric and $C_3$ | Einstein, flux kinetic, $C_3GG$ fixed. No new flat four-particle vertex below $d=8$ with 32 local supercharges. Higher powers of the free inverse propagator are contact on a separated image. | $d=8$ four-point $R^4,R^2(DG)^2,(DG)^4$, completion with more fields, $C_3X_8$. | The four-point amplitude is known. Evaluating a four-point representative on a curved background still leaves nonlinear terms. Boundary terms from field redefinitions matter. |
| HW, two bulk waves in an empty flat half-space | Linear phase is a choice of the position of the reflecting surface once measured length and all data are transformed. $d=4$ cubic phase is matched. $d=6$ fifth power is set to zero by matching in the paper. | $d=8$, $p_n^7$, one scalar elastic form factor. Massless wall states also give a nonanalytic $p_n^9\log$ contribution. | Sixteen supercharges fix relative polarizations. They do not by themselves set the fifth power to zero or give the seventh coefficient. |
| HW, background supergravity fields | Wall Gibbons–Hawking term fixed. $d=2$ normal constraint discussed below. | $d=4$ curvature, $DH$, $RH^2,H^2 DH,H^4$, Chern–Simons and flux data. At $d=6,8$ include terms with extra fields as well as extra derivatives. | We evaluate all intrinsic metric contractions through $d=4$ as specified below, a ten-dimensional nonlinear combination, and bounds on products through $d=8$. Flat two-point matching alone does not determine the nonlinear action. |
| HW, $E_8$ | No singlet linear in $F$. $d=4$ Yang–Mills and anomaly couplings matched. A massless three-vector $F^3$ vertex is forbidden by the sixteen supercharges. The Cartan insertion also vanishes. | $d=6$ two vectors and one bulk wave, $R F^2,H\,F DF,(DF)^2,H^2F^2$. $d=8$ four vectors, mixed $R^2F^2,(DH)^2 F^2$, more derivatives. | At generic timelike total tangent momentum the vector pair to one bulk particle has one polarization structure per color singlet. The first extra scalar factor is $p_n^2$. At four-vector order a $t_8$ structure is allowed. Its coefficient as an isolated HW wall term needs matching. |
| Frozen OM5 | Charge and tension fixed. No position or tensor multiplet. The $G^2$ test measures the incident-field contribution to the written density. Under the stated assumptions, the two-wave argument below rules out varying its coefficient as an isolated flat supersymmetric two-derivative response. | $d=4$ tidal response of the metric and form together. Nonlinear $RG^2,G^4$ and terms with derivatives, including normal derivatives, require care. | Fixed-point parity, 16 local supercharges and absence of a worldvolume propagator. The IIA O-plane amplitude gives a check on the tensor structure. No IIA coupling is assigned to an unwrapped M-plane. |
| Topological terms, fermions, global effects | Anomaly, parity, Bianchi identities and quantization fix some coefficients and relate others to changes of boundary data. | $C_3X_8$, wall and plane Wess–Zumino terms, fermionic partners, holonomy and images. | No classical fermion condensate is included. Fermions are included in the stated full flat multiplet sums. Local tests do not determine other winding diagrams. |

The classification concerns local short-distance supersymmetry of the unperturbed vacuum used for matching. The compactification itself breaks supersymmetry. Diffeomorphisms, gauge symmetry and the quotient alone would allow more terms, including lower-dimensional ones.

## 3. Direct HW terms

Use $J_{ab}=H_{aij}H_b{}^{ij}/2$, $T_{ab}=\mathrm{tr}(F_{ai}F_b{}^i)/2$, $I=T^a{}_a/2$, $L_{abcd}=H_{abm}H_{cd}{}^m$. All curvatures here are intrinsic. See [all endpoint values](static-2200-12.csv). The following is a spanning list. Identities reduce its size. At $d=4$, integrate by parts to put the derivatives on the two $H$'s. Contract a Riemann tensor with two $H$'s by tracing it twice, once, or zero times. Contract four three-forms by pairing them twice, by contracting two indices between a pair, or by contracting one index between each pair. These give the three quartics. The possible $DH\,HH$ contraction reduces to $dH\cdot L$ because antisymmetrizing three slots of $L$ projects it onto its four-form part. A divergence of $H$ contracts a symmetric tensor in this case. Epsilon contractions on the static internal fields vanish if they require ten internal legs. Explicit potentials and descent terms need their own treatment.

| $d$ | Density | $S$ on localized starting fields |
|---:|---|---:|
|4|$\mathcal R^2$ (scalar squared)|$-6.96\,10^{-10}$|
|4|$\mathcal R_{ab}^2$|$-6.69\,10^{-4}$|
|4|$\mathcal R_{abcd}^2$|$-2.67\,10^{-3}$|
|4|$\lVert DH\rVert^2,\ \lVert dH\rVert^2,\ \lVert D\cdot H\rVert^2$|$-1.33702\,10^{-3},\ -1.33706\,10^{-3},\ -6.12\,10^{-15}$|
|4|$\mathcal R\lVert H\rVert^2,\ \mathcal R_{ab}J^{ab},\ \mathcal R_{abcd}L^{abcd}$|$+1.39\,10^{-9},\ +1.24\,10^{-8},\ +1.10\,10^{-7}$|
|4|$(dH)_{abcd}L^{abcd}$|$+3.76\,10^{-10}$|
|4|$\lVert H\rVert^4,\ J_{ab}J^{ab},\ L_{abcd}L^{acbd}$|$-2.79\,10^{-9},\ -8.38\,10^{-9},\ -1.67\,10^{-8}$|
|6|$\mathcal R^3,\ \mathrm{tr}(\mathrm{Ric}^3),\ \mathcal R_{ab}{}^{cd}\mathcal R_{cd}{}^{ij}\mathcal R_{ij}{}^{ab}$|$+4.81\,10^{-23},\ +8.82\,10^{-12},\ +6.16\,10^{-11}$|

Individual large entries with quadratic pieces are tied together by the measured two-wave amplitude. In particular the linear monopole cancels between metric and form. See [the exact nonlinear integral for one specified combination](Wall-combination.md). The larger Riemann–flux contraction in the third group enters the Weitzenböck relation and is sensitive to basis choice. It is misleading to call it an independent new Wilson coefficient.

For the gauge terms use $\langle F,F\rangle=\mathrm{tr}(FF)/2$ for the color contraction. On this background $F$ is in one Cartan direction and is a simple two-form. Two gauge fields at $d=6$ allow the three curvature contractions, two kinetic contractions after Bianchi and parts, two $H F DF$ patterns, and the four $H^2F^2$ patterns. A $DH FF$ term can also be integrated by parts. With noncommuting fields keep commutators. At $d=8$, $E_8$ has no primitive degree-four symmetric Casimir. In this background the usual $t_8(\mathrm{tr}F^2)^2$ evaluates to $96I^2$.

| $d$ | Density | $S$ |
|---:|---|---:|
|6|$\mathcal R I,\ \mathcal R_{ab}T^{ab},\ \mathcal R_{abcd}\langle F^{ab},F^{cd}\rangle$|$+2.97\,10^{-12},\ +2.99\,10^{-12},\ +1.02\,10^{-13}$|
|6|$\lVert DF\rVert^2,\ \lVert D\cdot F\rVert^2$|$-2.99\,10^{-12},\ -4.59\,10^{-14}$|
|6|$\lVert H\rVert^2 I,\ J_{ab}T^{ab},\ (L_{abcd}, L_{acbd})\langle F^{ab},F^{cd}\rangle$|$-5.96\,10^{-12},\ -5.96\,10^{-12},\ -2.90\,10^{-15},\ -1.45\,10^{-15}$|
|6|$H_{abc}\langle F^{ab},D_iF^{ic}\rangle,\ H_{abc}\langle F^{ad},D_b F_{cd}\rangle$|both zero on this profile|
|8|$t_8(\mathrm{tr}F^2)^2,\ t_8\mathrm{tr}(FF)\mathcal R^{ij}\mathcal R_{ij}$|$-1.22\,10^{-12},\ -4.72\,10^{-18}$|

In the last expression $\mathcal R_{ij}$ is the curvature two-form, with component indices contracted into $t_8$ as in the code. For normalized $I^2$ the first number is $-1.27\,10^{-14}$. Changing the definition of a density changes its slope inversely to the change in its coefficient.

**Normal data.** The leading normal constraint is
$$\mathcal R+\tfrac12|H|^2=(\mathrm{tr}\,\mathcal K)^2-\mathcal K_{ab}\mathcal K^{ab}+\tfrac12|G_T|^2$$
in a source-free classical bulk collar, with extra normal stress if present. Consequently the very large separate $d=2$ intrinsic numbers in the raw CSV, and even their off-shell sum on the starting profile, cannot be interpreted as new forces after a length redefinition. With only the displayed YM junction condition $\mathcal K_{ab}=g_b(2T_{ab}-I\gamma_{ab}/3)$, $g_b=\pi\ell_{11}^3/2$, the first two terms together give $-6g_b^2 I^2$. This piece has $S=+1.88\,10^{-13}$. The YM part of $\mathcal K_{ab}\mathcal R^{ab}$ gives $+7.85\,10^{-12}$. On the homogeneous internal wall $F\wedge F$ and $\mathrm{tr}\,R\wedge R$ vanish. The localized curvature contribution to the boundary condition, normal stress, and a consistent change of source position and fields still have to be included when relevant. Normal derivatives can be reduced by the bulk equations in a smooth collar, keeping all the induced boundary sources. No general matching of those terms is claimed here.

## 4. How far do the numerical bounds extend?

For each product of $D^j\mathcal R,D^jH,D^jF$ choose a contraction whose absolute value is bounded by the product of the tensor norms. A sum of contractions carries the corresponding coefficients and multiplicities. First integrate by parts on the closed wall. If one factor has dimension greater than four and $d\le8$, move derivatives off it until each factor has dimension at most four. Each new term is counted in the resulting basis with its own coefficient. A lone differentiated field integrates to zero in a scalar made with a parallel invariant tensor. This procedure covers the intrinsic scalar products in question. It makes no assumption about cancellations. After these steps, the largest numerical upper estimates for $|S|$ are as follows. “At least three” counts covariant tensor factors, excluding metrics and invariant index contractions. The number of fields in the expansion of a curvature can be larger.

| $d$ | Metric and flux, at least three factors | At least four such factors | With gauge fields, any number of factors |
|---:|---:|---:|---:|
|4|$3.0\,10^{-7}$|$4.8\,10^{-9}$|leading gauge kinetic term fixed|
|6|$7.3\,10^{-10}$|$1.44\,10^{-14}$|$2.25\,10^{-10}$|
|8|$3.37\,10^{-12}$|$8.94\,10^{-17}$|$1.01\,10^{-13}$|

These are per-product estimates after the specified reduction. They use the *localized* array. They apply to the direct term only. For comparison, including the quadratic products gives $8.12\,10^{-3},2.98\,10^{-5},1.45\,10^{-7}$ for the three metric/flux rows. The physical flat quadratic terms must respect matching. The table is deliberately broader than the supersymmetric set.

Here is how to reproduce the bounds. At each wall point put $K_0=K$ at that point. Differentiate in the rectangular base using $K_0^{-1/3}\partial_i$, holding $K_0$ fixed in this step. Compute the norms of the symmetric derivatives of $K/K_0$ through order four from the periodic heat kernels. For a power of $K$ use the chain rule with absolute values of the coefficients and the product rule for norms. The frame commutator $C$, connection $\omega$ and $H$ are linear in $K^{-5/6}$ and $K^{-1/3}\partial_i\log K$, with constant coefficients. The code takes their matrix norms. For curvature use
$\lVert R\rVert\le2\lVert e\omega\rVert+2\lVert\omega\rVert^2+\lVert C\rVert\lVert\omega\rVert$.
For each covariant derivative add the frame derivative and $r\lVert\omega\rVert\lVert T\rVert$ for a rank-$r$ tensor. Include the variable factor in the frame derivative before taking another derivative. $F$ is Cartan so the gauge commutator vanishes here. Integrate the products with measure $K^{1/3}$, multiply by the common prefactor, add absolute bounds at the two endpoints and divide by $B_0$. See [envelopes.py](envelopes.py) and [all products](envelopes-2200-10.csv). The inequalities on the integrand are analytic. Quadrature and image truncations are checked numerically, without interval enclosures.

For a **single local insertion on a straight translated bulk line**, the coincidence kernel in the flat covering frame is constant along the wall. One can average the local projected symbol first or use its spatially averaged norm. The absolute weight for $n$ hard derivatives is computed from $\lVert\partial^n G_{11}(b)\rVert/G_{11}(b)$ in [the calculation](Calculation.md). Sum over the two orientations of a translation so odd total derivatives on a constant free propagator cancel. For one unit-norm projected symbol in the convention $\delta D=2\delta_\partial T\partial^n$, with two or four inverse powers of length on the remaining background, the largest estimates for $|S|$ are $1.18\,10^{-9},5.22\,10^{-12},3.55\,10^{-14}$ at $d=4,6,8$. With a background pair of $F$'s they are $4.83\,10^{-11},1.23\,10^{-13},5.47\,10^{-16}$. Multiply by the actual tensor, variation and polarization factors. This tests the terms with the most wave derivatives after the flat term. It omits symbols with more than four background dimensions, nonpolynomial projectors, rotated images, mixing diagrams and nonlocal changes of boundary conditions. No bound on the full loop follows by identifying one projected coefficient with a whole invariant.

## 5. Bulk, plane and wall amplitudes

See [Amplitudes.md](Amplitudes.md) for the coefficients, assumptions and checks. The largest freely varied **analytic empty-wall reflection** in this comparison is still the $p_n^7$ insertion once the lower orders are matched. The direct mixed wall terms are measurable as changes of the displayed density on the given fields. The numerical calculation found no additional large effect from the tested terms. Establishing this ordering for the complete theory requires the nonlinear fixed-flux HW action, the frozen-plane matching and the other diagrams. A local stability argument also needs variations in all the coupled fields.

## Reproduce

From this directory run `python -B verify_classification.py`. Python, NumPy and SciPy suffice. The script recomputes the static contractions, product bounds and leading terms, and checks their normalization, identities and convergence. [Calculation.md](Calculation.md) describes the screening tables and optional longer runs. The package includes the endpoint solver and all local inputs.
