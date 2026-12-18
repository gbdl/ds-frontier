## Reading the numbers

Let $m$ be the leading minimum, $s$ the nearby volume saddle and $B_0=V_0(s)-V_0(m)$. A coefficient $c$ changes the potential by $c U$. The signed number for the expression printed beside it is

$$S=\frac{U(s)-U(m)}{B_0},\qquad \frac{B(c)-B_0}{B_0}=cS+O(c^2).$$

Use $c=+1$ for the comparison. For example $-3.66\times10^{-7}$ means that the interaction lowers the barrier by $0.366$ parts per million to first order. The two numbers to subtract, in units of $B_0$, are in the linked CSVs. The [paper section](../paper-section/barrier-sensitivity.tex) gives a shorter selection. The [standalone reader](../paper-section/main.tex) includes that section followed by the lookup tables. Keep the matched interactions at their matched values. For known relative coefficients, evaluate their sum. For independent unknown terms, add the absolute changes weighted by the magnitudes of their coefficients.

### Contributions that have to be read together

With $P=-D^aD_a$ and $Q_j=\mathcal R_{abcd}P^j\mathcal R^{abcd}-2(D_a H_{bcd})P^j(D^a H^{bcd})/3!$, the comparison is as follows. The curved $Q_j$ specifies a representative. The flat two-wave relation alone does not determine its nonlinear completion.

| $c=1$ | Direct metric part | Direct flux part | Direct sum | Flat translated Casimir | Status of flat half-phase |
|---|---:|---:|---:|---:|---|
| $Q_0$ | $-2.67403946\times10^{-3}$ | $+2.67403773\times10^{-3}$ | $-1.73\times10^{-9}$ | $+3.77\times10^{-2}$ | cubic already matched |
| $Q_1$ | $-7.78756503\times10^{-6}$ | $+7.78761171\times10^{-6}$ | $+4.67\times10^{-11}$ | $+7.11\times10^{-5}$ | fifth power set to zero by matching |
| $Q_2$ | $-5.70087215\times10^{-8}$ | $+5.70091798\times10^{-8}$ | $+4.58\times10^{-13}$ | $-3.66\times10^{-7}$ | seventh power free here |
| $t_8t_8(R+D_{[a}H_{b]ij})^4$ even in the flux derivative, smooth bulk | $-5.18\times10^{-31}$ | $+3.47\times10^{-31}-2.03\times10^{-31}$ | $-3.74\times10^{-31}$ | $-8.71\times10^{-24}$ from two smooth fields and four derivatives on the wave | four-field normalization |

The direct sums use the unrounded numbers. The wall loop uses the common amplitude at both walls. Known supersymmetry removes the local flat vacuum and the periodic translations from this trace. The remaining paths are exponentially suppressed at short proper time. The much smaller direct remainder in the third row changes the displayed loop answer only beyond its last digit. Other diagrams are not assigned zero. See [paired direct values](paired-2200-12.csv), [reflection coefficients](screen-2200.csv), [bulk and plane examples](leading-2200-440.csv), [bulk wave](bulk_wave.log), [the full direct wall examples](static-2200-12.csv) and [additional scalar products](signed-2200-10.csv).

At the OM5, the **metric part alone** of the specified four-derivative tide gives $-1.89\times10^{-10}$ and the common forward amplitude normalization gives $+5.48\times10^{-16}$ from translations. Parallel BPS objects have no force in the flat supersymmetric comparison. The metric piece is a component for checking the normalization. The $E_8$ pair logarithm from the $\mathcal R_{ab}T^{ab}$ form factor gives $-2.43\times10^{-12}$ at scale $1/\ell_{11}$ in the normalization of the paper. The analytic part must use the same subtraction.

### What each product table bounds

The following columns concern the **direct** potential on the indicated background only. The arrow gives the signed answer for a particular indexed example. The two positive numbers are numerical upper estimates on $|S|$ for any **one** contraction in the indicated convention. They do not depend on picking a favorable sign, contracting the indices in a special way, or cancellation between the endpoints. When derivatives can go on different factors, the printed estimate is the largest over the distributions. [The endpoint data](catalogue-2200-9.csv) separate all 1,274 distributions. A single displayed product may include several linearly dependent contractions or no nonzero invariant at all.

* **Norm estimate.** Use a multilinear contraction of norm at most one, with Riemann and extrinsic curvature in component norm, $G,H$ in form norm, and $F$ in the norm $I^{1/2}$, $I=\mathrm{tr}(F_{ab}F^{ab})/4$. Integrate the product of norms with the positive measure at each endpoint. Add and divide by $B_0$. A self-trace or a sum of contractions can exceed unit norm.
* **Literal estimate.** This includes factors for a single explicitly indexed term with ordinary metric contractions, the indicated volume tensor if needed, and unit coefficient. Undo form normalizations with $\sqrt{4!},\sqrt{3!},2$ for $G,H,F$. A trace within a tensor costs at most the square root of the dimension. The remaining pairwise index sums obey repeated Cauchy–Schwarz. A normal five-dimensional volume tensor can cost $\sqrt{5!}$. Tangent volume tensors vanish here by external reflection or flatness. The gauge field has one Cartan direction. Commutator color tensors vanish there. A sum such as $t_8 t_8$ carries its own weights. These estimates deliberately overcount possible traces.
* A zero or a small number on these starting fields is no estimate of the second variation or of the complete loop. Unknown nonlinear coefficients have not been set to zero. The flat two-wave rows above, the matched charge, tension, anomaly data, kinetic terms and wall position are not independent deformations in these tables.

In the bulk $r$ is scalar curvature, $A=R_{abcd}R^{abcd}$, $g=|G|^2$, $h=|DG|^2$. On the wall $\mathcal R$ is scalar curvature in an explicit example, $u=|H|^2$, $J_{ab}=H_{aij}H_b{}^{ij}/2$, $L_{abcd}=H_{abm}H_{cd}{}^m$, $T_{ab}=\mathrm{tr}(F_{ai}F_b{}^i)/2$. A Riemann cube contracts index pairs without factors of $1/2$. Norms of differentiated forms divide by the factorial of the form rank alone. Explicit indices override shorthands. The positive estimates are rounded up from numerical quadrature. The quadrature and background approximations are not rigorous enclosures of a fully corrected solution.

[How to reproduce the numbers](Value-checks.md) explains the integrations and checks.
