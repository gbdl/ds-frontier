# Local bosonic operators through dimension eight

$D$ and the bulk four-form $G$ count one inverse length, $R$ and the wall gauge strength $F$ count two. $H=\iota_n G$ and the extrinsic curvature $K$ count one. In the action each scalar has coefficient $-c\,\ell_{11}^{d+9-D_{\rm space}}/(4\kappa_{11}^2)$ where $D_{\rm space}=11,10,6$ in the bulk, on the HW wall and at an OM5.

Read a row by putting the stated number of covariant derivatives on its products **in every distribution and order**, then contracting to a singlet. For instance $R H^2$ gives the scalar, Ricci and Riemann contractions displayed in the paper. This is a deliberately redundant starting list, before Bianchi, equations of motion, parts and supersymmetric completion. Some products give identically zero. A product that passes the bosonic symmetries is not necessarily an independently adjustable supersymmetric interaction.

* **Bulk.** Local 32-supercharge matching puts the first correction at $d=8$. For even $G$ count contract with metrics. For odd count also use one $\epsilon_{11}$. In a reduced bulk basis the even sector after four-point matching is $R^4,R^3G^2,R^2G^4,RG^6,G^8,R^2(DG)^2,RG^2(DG)^2,G^4(DG)^2,(DG)^4$. See [Garousi, eqs. 13–19 and 31 and appendix](https://arxiv.org/abs/2102.00639) for the indexed basis and the extra candidate fixed to zero. The longer table below keeps other representatives, so integrations by parts can be tracked on spaces with sources. Add $C_3\wedge X_8$ to the leading $C_3\wedge G\wedge G$.
* **HW.** At fourth order retain $\mathrm{tr}F^2$, the curvature-squared term and the gauge, flux and Lorentz completion with their matched data. At fixed nonzero $p_n$ the flat two-bulk-wave correction is a single scalar after parity, common to the multiplet. The linear phase defines the length. The cubic value and the vanishing fifth power are the paper's matching inputs. At three wall vectors an independent massless $F^3$ interaction is excluded by sixteen supercharges. Gauge commutators still occur. At four vectors the supersymmetric $t_8(\mathrm{tr}F^2)^2$ is a useful allowed tensor. See [Hořava and Witten](https://arxiv.org/abs/hep-th/9603142), [Moss](https://arxiv.org/abs/0810.1662) and [Green and Rudra](https://arxiv.org/abs/1604.00324).
* **OM5.** Hold charge and tension fixed. Use the regular incident fields, with the object's own pole removed. A normal index contributes one minus sign under the inversion and $G$ contributes another. Project each smooth tensor accordingly. Keep the six-dimensional tangent and five-dimensional normal metrics and volume forms available. Normal derivatives cannot be discarded as surface divergences. The [flat-wave argument](Amplitudes.md) restricts the putative two-derivative response with tension and charge matched. The [IIA O-plane result](https://arxiv.org/abs/1401.4180) is a useful comparison.
* **Casimir.** It is a nonlocal observable. There is no separate local Casimir operator in these lists. In the flat local multiplet sum, common terms cancel on contractible and periodic paths. Each supersymmetry-breaking translation has length $L>0$ and a heat-kernel factor $\exp[-L^2/(4\tau)]$ that wins over every finite power of $1/\tau$ as $\tau\to0$. Curvature, nontrivial transport and actual changes of the action need their own calculation.

The tables cover tensor scalars. The leading Einstein, flux and Gibbons–Hawking terms, Yang–Mills action, source charge and tension are part of the matched setup. Terms invariant only up to descent, including the boundary Chern–Simons data and Wess–Zumino terms, are retained with their quantized partners separately. Fermions in a supersymmetric completion are essential in the loop. The tables list bosonic field products.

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

## Bulk at the first corrected order

Smooth homogeneous product, with flat external directions. The localized bulk integral is outside this estimate. Odd $G$ requires the volume tensor.

| $d$ | Product | Norm estimate | Literal estimate | Examples and restrictions |
|---:|---|---:|---:|---|
| 8 | $G^{8}$ | $2.63\times10^{-33}$ | $8.72\times10^{-28}$ | $g^4 \mapsto -2.42\times10^{-33}$ |
| 8 | $RG^{6}$ | $4.35\times10^{-33}$ | $6.62\times10^{-28}$ | $rg^3 \mapsto +1.21\times10^{-33}$ |
| 8 | $R^{2}G^{4}$ | $7.21\times10^{-33}$ | $5.02\times10^{-28}$ | $Ag^2 \mapsto -6.64\times10^{-33}$ |
| 8 | $R^{3}G^{2}$ | $1.20\times10^{-32}$ | $3.81\times10^{-28}$ | $rAg \mapsto +3.31\times10^{-33}$ |
| 8 | $R^{4}$ | $1.98\times10^{-32}$ | $2.90\times10^{-28}$ | $A^2 \mapsto -1.82\times10^{-32}$ |
| 8 | $D(G^{7})$ | $0$ | $0$ | external epsilon |
| 8 | $D(RG^{5})$ | $0$ | $0$ | external epsilon |
| 8 | $D(R^{2}G^{3})$ | $0$ | $0$ | external epsilon |
| 8 | $D(R^{3}G)$ | $0$ | $0$ | external epsilon |
| 8 | $D^{2}(G^{6})$ | $1.61\times10^{-32}$ | $2.45\times10^{-27}$ | $g^2h \mapsto -1.21\times10^{-33}$ |
| 8 | $D^{2}(RG^{4})$ | $2.66\times10^{-32}$ | $1.86\times10^{-27}$ | $rgh \mapsto +6.03\times10^{-34}$ |
| 8 | $D^{2}(R^{2}G^{2})$ | $4.41\times10^{-32}$ | $1.41\times10^{-27}$ | $Ah \mapsto -3.31\times10^{-33}$ |
| 8 | $D^{2}(R^{3})$ | $7.30\times10^{-32}$ | $3.22\times10^{-28}$ |  |
| 8 | $D^{3}(G^{5})$ | $0$ | $0$ | external epsilon |
| 8 | $D^{3}(RG^{3})$ | $0$ | $0$ | external epsilon |
| 8 | $D^{3}(R^{2}G)$ | $0$ | $0$ | external epsilon |
| 8 | $D^{4}(G^{4})$ | $1.95\times10^{-31}$ | $1.36\times10^{-26}$ | $h^2 \mapsto -6.03\times10^{-34}$ |
| 8 | $D^{4}(RG^{2})$ | $3.22\times10^{-31}$ | $1.03\times10^{-26}$ |  |
| 8 | $D^{4}(R^{2})$ | $5.34\times10^{-31}$ | $7.10\times10^{-28}$ |  |
| 8 | $D^{5}(G^{3})$ | $0$ | $0$ | external epsilon |
| 8 | $D^{5}(RG)$ | $0$ | $0$ | external epsilon |
| 8 | $D^{6}(G^{2})$ | $3.91\times10^{-30}$ | $3.80\times10^{-26}$ |  |
| 8 | $D^{6}(R)$ | $0$ | $0$ | total tangent divergence |
| 8 | $D^{7}(G)$ | $0$ | $0$ | external epsilon |

## Intrinsic HW wall

The curvature is intrinsic and the derivatives tangential. For the signed terms odd in $H$ use the fixed positive $z$ normal. The independent flat two-wave information is in the paired rows above.

| $d$ | Product | Norm estimate | Literal estimate | Examples and restrictions |
|---:|---|---:|---:|---|
| 2 | $H^{2}$ | $3.51\times10^{4}$ | $2.11\times10^{5}$ | normal constraint and measured length. $u \mapsto -1.91\times10^{4}$ |
| 2 | $R$ | $6.07\times10^{5}$ | $6.07\times10^{6}$ | normal constraint and measured length. $\mathcal R \mapsto +9.52\times10^{3}$ |
| 2 | $D(H)$ | $0$ | $0$ | normal constraint and measured length. total tangent divergence |
| 4 | $F^{2}$ | $6.30\times10^{1}$ | $2.52\times10^{2}$ | matched. $I \mapsto -4.13\times10^{1}$ |
| 4 | $H^{4}$ | $4.80\times10^{-9}$ | $1.73\times10^{-7}$ | $u^2 \mapsto -2.79\times10^{-9}$. $J_{ab}J^{ab} \mapsto -8.38\times10^{-9}$. $L_{abcd}L^{acbd} \mapsto -1.67\times10^{-8}$ |
| 4 | $RH^{2}$ | $2.99\times10^{-7}$ | $1.80\times10^{-5}$ | $\mathcal R u \mapsto +1.39\times10^{-9}$. $\mathcal R_{ab}J^{ab} \mapsto +1.24\times10^{-8}$. $\mathcal R_{abcd}L^{abcd} \mapsto +1.10\times10^{-7}$ |
| 4 | $R^{2}$ | $7.36\times10^{-3}$ | $7.36\times10^{-1}$ | use paired flat response above. $\mathcal R^2 \mapsto -6.96\times10^{-10}$. $\mathrm{Ric}^2 \mapsto -6.69\times10^{-4}$. $\mathrm{Riem}^2 \mapsto -2.67\times10^{-3}$ |
| 4 | $D(H^{3})$ | $1.56\times10^{-7}$ | $7.24\times10^{-6}$ | $(dH)_{abcd}L^{abcd} \mapsto +3.76\times10^{-10}$ |
| 4 | $D(RH)$ | $0$ | $0$ | Bianchi and Ricci symmetry |
| 4 | $D^{2}(H^{2})$ | $4.06\times10^{-3}$ | $2.44\times10^{-1}$ | use paired flat response above. $\lVert DH\rVert^2 \mapsto -1.34\times10^{-3}$. $\lVert D\cdot H\rVert^2 \mapsto -6.12\times10^{-15}$. $\lVert dH\rVert^2 \mapsto -1.34\times10^{-3}$ |
| 4 | $D^{2}(R)$ | $0$ | $0$ | total tangent divergence |
| 4 | $D^{3}(H)$ | $0$ | $0$ | total tangent divergence |
| 6 | $F^{3}$ | $0$ | $0$ | Cartan color |
| 6 | $H^{2}F^{2}$ | $8.60\times10^{-12}$ | $2.07\times10^{-10}$ | $u I \mapsto -5.96\times10^{-12}$. $J_{ab}T^{ab} \mapsto -5.96\times10^{-12}$. $L_{abcd}\mathrm{tr}(F^{ab}F^{cd})/2 \mapsto -2.90\times10^{-15}$. $L_{acbd}\mathrm{tr}(F^{ab}F^{cd})/2 \mapsto -1.45\times10^{-15}$ |
| 6 | $H^{6}$ | $6.99\times10^{-22}$ | $1.51\times10^{-19}$ | $u^3 \mapsto -3.86\times10^{-22}$ |
| 6 | $RF^{2}$ | $1.50\times10^{-10}$ | $5.99\times10^{-9}$ | $\mathcal R I \mapsto +2.97\times10^{-12}$. $\mathcal R_{ab}T^{ab} \mapsto +2.99\times10^{-12}$. $\mathcal R_{abcd}\mathrm{tr}(F^{ab}F^{cd})/2 \mapsto +1.02\times10^{-13}$ |
| 6 | $RH^{4}$ | $4.05\times10^{-19}$ | $1.46\times10^{-16}$ | $\mathcal R u^2 \mapsto +1.93\times10^{-22}$ |
| 6 | $R^{2}H^{2}$ | $1.31\times10^{-14}$ | $7.81\times10^{-12}$ | $\mathcal R^2 u \mapsto -9.63\times10^{-23}$ |
| 6 | $R^{3}$ | $6.71\times10^{-10}$ | $6.71\times10^{-7}$ | $\mathcal R^3 \mapsto +4.81\times10^{-23}$. $\mathrm{tr}(\mathrm{Ric}^3) \mapsto +8.82\times10^{-12}$. $\mathrm{tr}(\mathrm{Riem}^3) \mapsto +6.16\times10^{-11}$ |
| 6 | $D(HF^{2})$ | $8.62\times10^{-11}$ | $2.67\times10^{-9}$ | $(dH)_{abcd}\mathrm{tr}(F^{ab}F^{cd})/2 \mapsto 0$ |
| 6 | $D(H^{5})$ | $2.04\times10^{-19}$ | $5.67\times10^{-17}$ |  |
| 6 | $D(RH^{3})$ | $1.44\times10^{-14}$ | $3.03\times10^{-12}$ |  |
| 6 | $D(R^{2}H)$ | $5.09\times10^{-10}$ | $2.60\times10^{-7}$ |  |
| 6 | $D^{2}(F^{2})$ | $2.25\times10^{-10}$ | $8.97\times10^{-9}$ | $\lVert DF\rVert^2 \mapsto -2.99\times10^{-12}$. $\lVert D\cdot F\rVert^2 \mapsto -4.59\times10^{-14}$ |
| 6 | $D^{2}(H^{4})$ | $7.16\times10^{-15}$ | $2.58\times10^{-12}$ |  |
| 6 | $D^{2}(RH^{2})$ | $7.29\times10^{-10}$ | $1.53\times10^{-7}$ |  |
| 6 | $D^{2}(R^{2})$ | $2.98\times10^{-5}$ | $9.42\times10^{-3}$ | use paired flat response above |
| 6 | $D^{3}(H^{3})$ | $3.65\times10^{-10}$ | $1.70\times10^{-7}$ |  |
| 6 | $D^{3}(RH)$ | $4.93\times10^{-5}$ | $1.16\times10^{-2}$ |  |
| 6 | $D^{4}(H^{2})$ | $2.47\times10^{-5}$ | $4.68\times10^{-3}$ | use paired flat response above |
| 6 | $D^{4}(R)$ | $0$ | $0$ | total tangent divergence |
| 6 | $D^{5}(H)$ | $0$ | $0$ | total tangent divergence |
| 8 | $F^{4}$ | $1.56\times10^{-14}$ | $2.49\times10^{-13}$ | $I^2 \mapsto -1.27\times10^{-14}$. $t_8(\mathrm{tr}F^2)^2 \mapsto -1.22\times10^{-12}$ |
| 8 | $H^{2}F^{3}$ | $0$ | $0$ | Cartan color |
| 8 | $H^{4}F^{2}$ | $1.23\times10^{-24}$ | $1.77\times10^{-22}$ | $u^2 I \mapsto -8.12\times10^{-25}$ |
| 8 | $H^{8}$ | $1.31\times10^{-34}$ | $1.69\times10^{-31}$ | $u^4 \mapsto -5.56\times10^{-35}$ |
| 8 | $RF^{3}$ | $0$ | $0$ | Cartan color |
| 8 | $RH^{2}F^{2}$ | $7.70\times10^{-23}$ | $1.85\times10^{-20}$ | $\mathcal R u I \mapsto +4.06\times10^{-25}$ |
| 8 | $RH^{6}$ | $8.19\times10^{-31}$ | $1.77\times10^{-27}$ | $\mathcal R u^3 \mapsto +2.77\times10^{-35}$ |
| 8 | $R^{2}F^{2}$ | $1.88\times10^{-18}$ | $7.49\times10^{-16}$ | $\mathcal R^2 I \mapsto -2.02\times10^{-25}$. $\mathcal R_{abcd}^2 I \mapsto -8.02\times10^{-19}$ |
| 8 | $R^{2}H^{4}$ | $2.74\times10^{-26}$ | $9.83\times10^{-23}$ | $\mathcal R^2 u^2 \mapsto -1.38\times10^{-35}$ |
| 8 | $R^{3}H^{2}$ | $1.25\times10^{-21}$ | $7.49\times10^{-18}$ | $\mathcal R^3 u \mapsto +6.91\times10^{-36}$ |
| 8 | $R^{4}$ | $8.94\times10^{-17}$ | $8.94\times10^{-13}$ | $\mathcal R^4 \mapsto -3.45\times10^{-36}$ |
| 8 | $D(HF^{3})$ | $0$ | $0$ | Cartan color |
| 8 | $D(H^{3}F^{2})$ | $4.02\times10^{-23}$ | $7.46\times10^{-21}$ |  |
| 8 | $D(H^{7})$ | $4.10\times10^{-31}$ | $6.85\times10^{-28}$ |  |
| 8 | $D(RHF^{2})$ | $2.07\times10^{-18}$ | $2.91\times10^{-16}$ |  |
| 8 | $D(RH^{5})$ | $3.09\times10^{-26}$ | $3.81\times10^{-23}$ |  |
| 8 | $D(R^{2}H^{3})$ | $1.09\times10^{-21}$ | $2.90\times10^{-18}$ |  |
| 8 | $D(R^{3}H)$ | $5.15\times10^{-17}$ | $3.47\times10^{-13}$ |  |
| 8 | $D^{2}(F^{3})$ | $0$ | $0$ | Cartan color |
| 8 | $D^{2}(H^{2}F^{2})$ | $1.04\times10^{-18}$ | $2.48\times10^{-16}$ | $\lVert DH\rVert^2 I \mapsto -4.01\times10^{-19}$ |
| 8 | $D^{2}(H^{6})$ | $1.55\times10^{-26}$ | $3.33\times10^{-23}$ |  |
| 8 | $D^{2}(RF^{2})$ | $1.01\times10^{-13}$ | $1.28\times10^{-11}$ |  |
| 8 | $D^{2}(RH^{4})$ | $1.56\times10^{-21}$ | $1.96\times10^{-18}$ |  |
| 8 | $D^{2}(R^{2}H^{2})$ | $5.93\times10^{-17}$ | $1.55\times10^{-13}$ |  |
| 8 | $D^{2}(R^{3})$ | $3.37\times10^{-12}$ | $1.07\times10^{-8}$ |  |
| 8 | $D^{3}(HF^{2})$ | $5.04\times10^{-14}$ | $1.57\times10^{-11}$ |  |
| 8 | $D^{3}(H^{5})$ | $7.80\times10^{-22}$ | $2.18\times10^{-18}$ |  |
| 8 | $D^{3}(RH^{3})$ | $1.04\times10^{-16}$ | $1.38\times10^{-13}$ |  |
| 8 | $D^{3}(R^{2}H)$ | $4.31\times10^{-12}$ | $1.31\times10^{-8}$ |  |
| 8 | $D^{4}(F^{2})$ | $1.35\times10^{-13}$ | $1.70\times10^{-11}$ |  |
| 8 | $D^{4}(H^{4})$ | $5.18\times10^{-17}$ | $5.90\times10^{-14}$ |  |
| 8 | $D^{4}(RH^{2})$ | $8.24\times10^{-12}$ | $5.06\times10^{-9}$ |  |
| 8 | $D^{4}(R^{2})$ | $3.81\times10^{-7}$ | $3.81\times10^{-4}$ | use paired flat response above |
| 8 | $D^{5}(H^{3})$ | $4.12\times10^{-12}$ | $6.06\times10^{-9}$ |  |
| 8 | $D^{5}(RH)$ | $7.68\times10^{-7}$ | $4.66\times10^{-4}$ |  |
| 8 | $D^{6}(H^{2})$ | $3.84\times10^{-7}$ | $2.31\times10^{-4}$ | use paired flat response above |
| 8 | $D^{6}(R)$ | $0$ | $0$ | total tangent divergence |
| 8 | $D^{7}(H)$ | $0$ | $0$ | total tangent divergence |

## OM5

Split all indices, including derivative indices, according to the fixed-plane parity. Use the regular field with the free-space pole subtracted. The reference lattice is rectangular. Odd dimensions give no singlet.

| $d$ | Product | Norm estimate | Literal estimate | Examples and restrictions |
|---:|---|---:|---:|---|
| 2 | $G^{2}$ | $1.45\times10^{-9}$ | $3.47\times10^{-8}$ | constrained flat response |
| 2 | $R$ | $2.72\times10^{-3}$ | $2.99\times10^{-2}$ | constrained flat response |
| 2 | $D(G)$ | $1.23\times10^{-3}$ | $2.19\times10^{-1}$ | constrained flat response |
| 4 | $G^{4}$ | $1.77\times10^{-22}$ | $1.02\times10^{-19}$ |  |
| 4 | $RG^{2}$ | $3.28\times10^{-16}$ | $8.65\times10^{-14}$ |  |
| 4 | $R^{2}$ | $6.10\times10^{-10}$ | $7.38\times10^{-8}$ |  |
| 4 | $D(G^{3})$ | $1.49\times10^{-16}$ | $6.33\times10^{-13}$ |  |
| 4 | $D(RG)$ | $2.76\times10^{-10}$ | $5.41\times10^{-7}$ |  |
| 4 | $D^{2}(G^{2})$ | $1.25\times10^{-10}$ | $3.30\times10^{-8}$ |  |
| 4 | $D^{2}(R)$ | $3.34\times10^{-9}$ | $1.22\times10^{-7}$ |  |
| 4 | $D^{3}(G)$ | $2.34\times10^{-9}$ | $4.57\times10^{-6}$ |  |
| 6 | $G^{6}$ | $2.22\times10^{-35}$ | $3.07\times10^{-31}$ |  |
| 6 | $RG^{4}$ | $4.08\times10^{-29}$ | $2.59\times10^{-25}$ |  |
| 6 | $R^{2}G^{2}$ | $7.51\times10^{-23}$ | $2.19\times10^{-19}$ |  |
| 6 | $R^{3}$ | $1.39\times10^{-16}$ | $1.85\times10^{-13}$ |  |
| 6 | $D(G^{5})$ | $1.85\times10^{-29}$ | $1.89\times10^{-24}$ |  |
| 6 | $D(RG^{3})$ | $3.40\times10^{-23}$ | $1.60\times10^{-18}$ |  |
| 6 | $D(R^{2}G)$ | $6.29\times10^{-17}$ | $1.36\times10^{-12}$ |  |
| 6 | $D^{2}(G^{4})$ | $1.54\times10^{-23}$ | $9.74\times10^{-20}$ |  |
| 6 | $D^{2}(RG^{2})$ | $2.85\times10^{-17}$ | $8.26\times10^{-14}$ |  |
| 6 | $D^{2}(R^{2})$ | $6.58\times10^{-12}$ | $2.64\times10^{-9}$ |  |
| 6 | $D^{3}(G^{3})$ | $1.29\times10^{-17}$ | $6.04\times10^{-13}$ |  |
| 6 | $D^{3}(RG)$ | $2.98\times10^{-12}$ | $6.41\times10^{-8}$ |  |
| 6 | $D^{4}(G^{2})$ | $1.35\times10^{-12}$ | $3.91\times10^{-9}$ |  |
| 6 | $D^{4}(R)$ | $2.15\times10^{-10}$ | $2.61\times10^{-8}$ |  |
| 6 | $D^{5}(G)$ | $1.38\times10^{-10}$ | $8.92\times10^{-7}$ |  |
| 8 | $G^{8}$ | $2.82\times10^{-48}$ | $9.36\times10^{-43}$ |  |
| 8 | $RG^{6}$ | $5.16\times10^{-42}$ | $7.85\times10^{-37}$ |  |
| 8 | $R^{2}G^{4}$ | $9.45\times10^{-36}$ | $6.59\times10^{-31}$ |  |
| 8 | $R^{3}G^{2}$ | $1.74\times10^{-29}$ | $5.55\times10^{-25}$ |  |
| 8 | $R^{4}$ | $3.20\times10^{-23}$ | $4.68\times10^{-19}$ |  |
| 8 | $D(G^{7})$ | $2.34\times10^{-42}$ | $5.74\times10^{-36}$ |  |
| 8 | $D(RG^{5})$ | $4.28\times10^{-36}$ | $4.82\times10^{-30}$ |  |
| 8 | $D(R^{2}G^{3})$ | $7.85\times10^{-30}$ | $4.06\times10^{-24}$ |  |
| 8 | $D(R^{3}G)$ | $1.45\times10^{-23}$ | $3.43\times10^{-18}$ |  |
| 8 | $D^{2}(G^{6})$ | $1.94\times10^{-36}$ | $2.94\times10^{-31}$ |  |
| 8 | $D^{2}(RG^{4})$ | $3.55\times10^{-30}$ | $2.48\times10^{-25}$ |  |
| 8 | $D^{2}(R^{2}G^{2})$ | $6.54\times10^{-24}$ | $2.09\times10^{-19}$ |  |
| 8 | $D^{2}(R^{3})$ | $1.51\times10^{-18}$ | $6.64\times10^{-15}$ |  |
| 8 | $D^{3}(G^{5})$ | $1.61\times10^{-30}$ | $1.82\times10^{-24}$ |  |
| 8 | $D^{3}(RG^{3})$ | $2.96\times10^{-24}$ | $1.53\times10^{-18}$ |  |
| 8 | $D^{3}(R^{2}G)$ | $6.80\times10^{-19}$ | $1.62\times10^{-13}$ |  |
| 8 | $D^{4}(G^{4})$ | $1.34\times10^{-24}$ | $9.32\times10^{-20}$ |  |
| 8 | $D^{4}(RG^{2})$ | $3.08\times10^{-19}$ | $9.83\times10^{-15}$ |  |
| 8 | $D^{4}(R^{2})$ | $1.54\times10^{-13}$ | $2.04\times10^{-10}$ |  |
| 8 | $D^{5}(G^{3})$ | $1.40\times10^{-19}$ | $7.19\times10^{-14}$ |  |
| 8 | $D^{5}(RG)$ | $6.93\times10^{-14}$ | $4.95\times10^{-9}$ |  |
| 8 | $D^{6}(G^{2})$ | $3.14\times10^{-14}$ | $4.64\times10^{-10}$ |  |
| 8 | $D^{6}(R)$ | $1.64\times10^{-11}$ | $6.56\times10^{-9}$ |  |
| 8 | $D^{7}(G)$ | $1.01\times10^{-11}$ | $2.16\times10^{-7}$ |  |

## HW with normal data left explicit

An alternative representation. Use the projected ambient jets of the smooth periodic field. A row containing the second fundamental form $K$ uses **only the Yang–Mills contribution** to the junction condition, $K_{ab}=(\pi\ell_{11}^3/2)(2T_{ab}-I\gamma_{ab}/3)$, with the other tensors on the same incident geometry. These substitutions test pieces and do not enforce the full one-sided equations. Do not add this table to the intrinsic one.

| $d$ | Product | Norm estimate | Literal estimate | Examples and restrictions |
|---:|---|---:|---:|---|
| 1 | $G$ | $0$ | $0$ | reflection of incident field |
| 1 | $K$ | $2.51\times10^{2}$ | $8.33\times10^{2}$ | YM junction piece |
| 2 | $G^{2}$ | $3.51\times10^{4}$ | $8.42\times10^{5}$ |  |
| 2 | $GK$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 2 | $K^{2}$ | $2.48\times10^{-13}$ | $2.73\times10^{-12}$ | YM junction piece. $(\mathrm{tr} K)^2 \mapsto -1.39\times10^{-14}$. $K_{ab}K^{ab} \mapsto -2.02\times10^{-13}$ |
| 2 | $R$ | $6.82\times10^{5}$ | $7.50\times10^{6}$ |  |
| 2 | $D(G)$ | $0$ | $0$ | antisymmetry |
| 2 | $D(K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 3 | $G^{3}$ | $0$ | $0$ | reflection of incident field |
| 3 | $G^{2}K$ | $3.43\times10^{-11}$ | $2.73\times10^{-9}$ | YM junction piece |
| 3 | $GK^{2}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 3 | $K^{3}$ | $2.55\times10^{-28}$ | $9.29\times10^{-27}$ | YM junction piece |
| 3 | $RG$ | $0$ | $0$ | reflection of incident field |
| 3 | $RK$ | $6.70\times10^{-10}$ | $2.45\times10^{-8}$ | YM junction piece |
| 3 | $D(G^{2})$ | $0$ | $0$ | reflection of incident field |
| 3 | $D(GK)$ | $3.98\times10^{-10}$ | $2.15\times10^{-8}$ | YM junction piece |
| 3 | $D(K^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 3 | $D(R)$ | $0$ | $0$ | reflection of incident field |
| 3 | $D^{2}(G)$ | $0$ | $0$ | reflection of incident field |
| 3 | $D^{2}(K)$ | $0$ | $0$ | YM junction piece. total tangent divergence |
| 4 | $F^{2}$ | $6.30\times10^{1}$ | $2.52\times10^{2}$ | matched |
| 4 | $G^{4}$ | $4.80\times10^{-9}$ | $2.77\times10^{-6}$ |  |
| 4 | $G^{3}K$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 4 | $G^{2}K^{2}$ | $3.52\times10^{-26}$ | $9.28\times10^{-24}$ | YM junction piece |
| 4 | $GK^{3}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 4 | $K^{4}$ | $2.69\times10^{-43}$ | $3.25\times10^{-41}$ | YM junction piece |
| 4 | $RG^{2}$ | $3.82\times10^{-7}$ | $1.01\times10^{-4}$ |  |
| 4 | $RGK$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 4 | $RK^{2}$ | $6.91\times10^{-25}$ | $8.36\times10^{-23}$ | YM junction piece |
| 4 | $R^{2}$ | $1.80\times10^{-2}$ | $2.18\times10^{0}$ |  |
| 4 | $D(G^{3})$ | $1.86\times10^{-7}$ | $7.25\times10^{-5}$ |  |
| 4 | $D(G^{2}K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 4 | $D(GK^{2})$ | $4.09\times10^{-25}$ | $7.31\times10^{-23}$ | YM junction piece |
| 4 | $D(K^{3})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 4 | $D(RG)$ | $1.41\times10^{-2}$ | $1.46\times10^{0}$ |  |
| 4 | $D(RK)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 4 | $D^{2}(G^{2})$ | $6.35\times10^{-3}$ | $1.68\times10^{0}$ |  |
| 4 | $D^{2}(GK)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 4 | $D^{2}(K^{2})$ | $1.09\times10^{-24}$ | $3.95\times10^{-23}$ | YM junction piece |
| 4 | $D^{2}(R)$ | $9.31\times10^{2}$ | $3.40\times10^{4}$ |  |
| 4 | $D^{3}(G)$ | $4.21\times10^{2}$ | $7.53\times10^{4}$ |  |
| 4 | $D^{3}(K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 5 | $GF^{2}$ | $0$ | $0$ | reflection of incident field |
| 5 | $G^{5}$ | $0$ | $0$ | reflection of incident field |
| 5 | $G^{4}K$ | $4.89\times10^{-24}$ | $9.35\times10^{-21}$ | YM junction piece |
| 5 | $G^{3}K^{2}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 5 | $G^{2}K^{3}$ | $3.70\times10^{-41}$ | $3.24\times10^{-38}$ | YM junction piece |
| 5 | $GK^{4}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 5 | $KF^{2}$ | $6.21\times10^{-14}$ | $8.23\times10^{-13}$ | YM junction piece |
| 5 | $K^{5}$ | $2.87\times10^{-58}$ | $1.15\times10^{-55}$ | YM junction piece |
| 5 | $RG^{3}$ | $0$ | $0$ | reflection of incident field |
| 5 | $RG^{2}K$ | $3.93\times10^{-22}$ | $3.44\times10^{-19}$ | YM junction piece |
| 5 | $RGK^{2}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 5 | $RK^{3}$ | $7.31\times10^{-40}$ | $2.94\times10^{-37}$ | YM junction piece |
| 5 | $R^{2}G$ | $0$ | $0$ | reflection of incident field |
| 5 | $R^{2}K$ | $1.83\times10^{-17}$ | $7.33\times10^{-15}$ | YM junction piece |
| 5 | $D(F^{2})$ | $0$ | $0$ | reflection of incident field |
| 5 | $D(G^{4})$ | $0$ | $0$ | reflection of incident field |
| 5 | $D(G^{3}K)$ | $1.91\times10^{-22}$ | $2.47\times10^{-19}$ | YM junction piece |
| 5 | $D(G^{2}K^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 5 | $D(GK^{3})$ | $4.33\times10^{-40}$ | $2.57\times10^{-37}$ | YM junction piece |
| 5 | $D(K^{4})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 5 | $D(RG^{2})$ | $0$ | $0$ | reflection of incident field |
| 5 | $D(RGK)$ | $1.43\times10^{-17}$ | $4.90\times10^{-15}$ | YM junction piece |
| 5 | $D(RK^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 5 | $D(R^{2})$ | $0$ | $0$ | reflection of incident field |
| 5 | $D^{2}(G^{3})$ | $0$ | $0$ | reflection of incident field |
| 5 | $D^{2}(G^{2}K)$ | $6.44\times10^{-18}$ | $5.64\times10^{-15}$ | YM junction piece |
| 5 | $D^{2}(GK^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 5 | $D^{2}(K^{3})$ | $1.15\times10^{-39}$ | $1.39\times10^{-37}$ | YM junction piece |
| 5 | $D^{2}(RG)$ | $0$ | $0$ | reflection of incident field |
| 5 | $D^{2}(RK)$ | $9.30\times10^{-13}$ | $1.13\times10^{-10}$ | YM junction piece |
| 5 | $D^{3}(G^{2})$ | $0$ | $0$ | reflection of incident field |
| 5 | $D^{3}(GK)$ | $4.21\times10^{-13}$ | $2.50\times10^{-10}$ | YM junction piece |
| 5 | $D^{3}(K^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 5 | $D^{3}(R)$ | $0$ | $0$ | reflection of incident field |
| 5 | $D^{4}(G)$ | $0$ | $0$ | reflection of incident field |
| 5 | $D^{4}(K)$ | $0$ | $0$ | YM junction piece. total tangent divergence |
| 6 | $F^{3}$ | $0$ | $0$ | Cartan color |
| 6 | $G^{2}F^{2}$ | $8.60\times10^{-12}$ | $8.26\times10^{-10}$ |  |
| 6 | $G^{6}$ | $6.99\times10^{-22}$ | $9.66\times10^{-18}$ |  |
| 6 | $G^{5}K$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $G^{4}K^{2}$ | $5.13\times10^{-39}$ | $3.25\times10^{-35}$ | YM junction piece |
| 6 | $G^{3}K^{3}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $G^{2}K^{4}$ | $3.94\times10^{-56}$ | $1.15\times10^{-52}$ | YM junction piece |
| 6 | $GKF^{2}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $GK^{5}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $K^{2}F^{2}$ | $6.39\times10^{-29}$ | $2.81\times10^{-27}$ | YM junction piece |
| 6 | $K^{6}$ | $3.08\times10^{-73}$ | $4.09\times10^{-70}$ | YM junction piece |
| 6 | $RF^{2}$ | $1.68\times10^{-10}$ | $7.40\times10^{-9}$ |  |
| 6 | $RG^{4}$ | $5.73\times10^{-19}$ | $3.63\times10^{-15}$ |  |
| 6 | $RG^{3}K$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $RG^{2}K^{2}$ | $4.16\times10^{-37}$ | $1.21\times10^{-33}$ | YM junction piece |
| 6 | $RGK^{3}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $RK^{4}$ | $7.84\times10^{-55}$ | $1.05\times10^{-51}$ | YM junction piece |
| 6 | $R^{2}G^{2}$ | $3.40\times10^{-14}$ | $9.86\times10^{-11}$ |  |
| 6 | $R^{2}GK$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $R^{2}K^{2}$ | $1.92\times10^{-32}$ | $2.56\times10^{-29}$ | YM junction piece |
| 6 | $R^{3}$ | $4.04\times10^{-9}$ | $5.38\times10^{-6}$ |  |
| 6 | $D(GF^{2})$ | $9.97\times10^{-11}$ | $6.48\times10^{-9}$ |  |
| 6 | $D(G^{5})$ | $2.61\times10^{-19}$ | $2.45\times10^{-15}$ |  |
| 6 | $D(G^{4}K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $D(G^{3}K^{2})$ | $2.02\times10^{-37}$ | $8.67\times10^{-34}$ | YM junction piece |
| 6 | $D(G^{2}K^{3})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $D(GK^{4})$ | $4.63\times10^{-55}$ | $9.10\times10^{-52}$ | YM junction piece |
| 6 | $D(KF^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $D(K^{5})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $D(RG^{3})$ | $2.74\times10^{-14}$ | $6.59\times10^{-11}$ |  |
| 6 | $D(RG^{2}K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $D(RGK^{2})$ | $1.50\times10^{-32}$ | $1.71\times10^{-29}$ | YM junction piece |
| 6 | $D(RK^{3})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $D(R^{2}G)$ | $1.83\times10^{-9}$ | $3.59\times10^{-6}$ |  |
| 6 | $D(R^{2}K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $D^{2}(F^{2})$ | $2.25\times10^{-10}$ | $9.87\times10^{-9}$ |  |
| 6 | $D^{2}(G^{4})$ | $1.24\times10^{-14}$ | $7.83\times10^{-11}$ |  |
| 6 | $D^{2}(G^{3}K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $D^{2}(G^{2}K^{2})$ | $6.77\times10^{-33}$ | $1.97\times10^{-29}$ | YM junction piece |
| 6 | $D^{2}(GK^{3})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $D^{2}(K^{4})$ | $1.23\times10^{-54}$ | $4.92\times10^{-52}$ | YM junction piece |
| 6 | $D^{2}(RG^{2})$ | $1.80\times10^{-9}$ | $2.40\times10^{-6}$ |  |
| 6 | $D^{2}(RGK)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $D^{2}(RK^{2})$ | $9.68\times10^{-28}$ | $3.89\times10^{-25}$ | YM junction piece |
| 6 | $D^{2}(R^{2})$ | $1.50\times10^{-4}$ | $6.00\times10^{-2}$ |  |
| 6 | $D^{3}(G^{3})$ | $8.14\times10^{-10}$ | $3.49\times10^{-6}$ |  |
| 6 | $D^{3}(G^{2}K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $D^{3}(GK^{2})$ | $4.38\times10^{-28}$ | $8.61\times10^{-25}$ | YM junction piece |
| 6 | $D^{3}(K^{3})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $D^{3}(RG)$ | $1.62\times10^{-4}$ | $1.33\times10^{-1}$ |  |
| 6 | $D^{3}(RK)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $D^{4}(G^{2})$ | $7.29\times10^{-5}$ | $2.12\times10^{-1}$ |  |
| 6 | $D^{4}(GK)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 6 | $D^{4}(K^{2})$ | $6.98\times10^{-28}$ | $8.44\times10^{-26}$ | YM junction piece |
| 6 | $D^{4}(R)$ | $1.79\times10^{1}$ | $2.17\times10^{3}$ |  |
| 6 | $D^{5}(G)$ | $8.10\times10^{0}$ | $4.80\times10^{3}$ |  |
| 6 | $D^{5}(K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $GF^{3}$ | $0$ | $0$ | Cartan color |
| 7 | $G^{3}F^{2}$ | $0$ | $0$ | reflection of incident field |
| 7 | $G^{7}$ | $0$ | $0$ | reflection of incident field |
| 7 | $G^{6}K$ | $7.32\times10^{-37}$ | $3.36\times10^{-32}$ | YM junction piece |
| 7 | $G^{5}K^{2}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $G^{4}K^{3}$ | $5.47\times10^{-54}$ | $1.15\times10^{-49}$ | YM junction piece |
| 7 | $G^{3}K^{4}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $G^{2}KF^{2}$ | $8.81\times10^{-27}$ | $2.81\times10^{-24}$ | YM junction piece |
| 7 | $G^{2}K^{5}$ | $4.23\times10^{-71}$ | $4.07\times10^{-67}$ | YM junction piece |
| 7 | $GK^{2}F^{2}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $GK^{6}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $KF^{3}$ | $0$ | $0$ | YM junction piece. Cartan color |
| 7 | $K^{3}F^{2}$ | $6.73\times10^{-44}$ | $9.82\times10^{-42}$ | YM junction piece |
| 7 | $K^{7}$ | $3.31\times10^{-88}$ | $1.46\times10^{-84}$ | YM junction piece |
| 7 | $RGF^{2}$ | $0$ | $0$ | reflection of incident field |
| 7 | $RG^{5}$ | $0$ | $0$ | reflection of incident field |
| 7 | $RG^{4}K$ | $6.05\times10^{-34}$ | $1.27\times10^{-29}$ | YM junction piece |
| 7 | $RG^{3}K^{2}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $RG^{2}K^{3}$ | $4.46\times10^{-52}$ | $4.30\times10^{-48}$ | YM junction piece |
| 7 | $RGK^{4}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $RKF^{2}$ | $1.74\times10^{-25}$ | $2.53\times10^{-23}$ | YM junction piece |
| 7 | $RK^{5}$ | $8.47\times10^{-70}$ | $3.74\times10^{-66}$ | YM junction piece |
| 7 | $R^{2}G^{3}$ | $0$ | $0$ | reflection of incident field |
| 7 | $R^{2}G^{2}K$ | $3.56\times10^{-29}$ | $3.43\times10^{-25}$ | YM junction piece |
| 7 | $R^{2}GK^{2}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $R^{2}K^{3}$ | $2.06\times10^{-47}$ | $9.07\times10^{-44}$ | YM junction piece |
| 7 | $R^{3}G$ | $0$ | $0$ | reflection of incident field |
| 7 | $R^{3}K$ | $4.19\times10^{-24}$ | $1.85\times10^{-20}$ | YM junction piece |
| 7 | $D(F^{3})$ | $0$ | $0$ | Cartan color |
| 7 | $D(G^{2}F^{2})$ | $0$ | $0$ | reflection of incident field |
| 7 | $D(G^{6})$ | $0$ | $0$ | reflection of incident field |
| 7 | $D(G^{5}K)$ | $2.76\times10^{-34}$ | $8.55\times10^{-30}$ | YM junction piece |
| 7 | $D(G^{4}K^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $D(G^{3}K^{3})$ | $2.17\times10^{-52}$ | $3.09\times10^{-48}$ | YM junction piece |
| 7 | $D(G^{2}K^{4})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $D(GKF^{2})$ | $1.03\times10^{-25}$ | $2.22\times10^{-23}$ | YM junction piece |
| 7 | $D(GK^{5})$ | $5.00\times10^{-70}$ | $3.26\times10^{-66}$ | YM junction piece |
| 7 | $D(K^{2}F^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $D(K^{6})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $D(RF^{2})$ | $0$ | $0$ | reflection of incident field |
| 7 | $D(RG^{4})$ | $0$ | $0$ | reflection of incident field |
| 7 | $D(RG^{3}K)$ | $2.86\times10^{-29}$ | $2.29\times10^{-25}$ | YM junction piece |
| 7 | $D(RG^{2}K^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $D(RGK^{3})$ | $1.61\times10^{-47}$ | $6.06\times10^{-44}$ | YM junction piece |
| 7 | $D(RK^{4})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $D(R^{2}G^{2})$ | $0$ | $0$ | reflection of incident field |
| 7 | $D(R^{2}GK)$ | $1.90\times10^{-24}$ | $1.24\times10^{-20}$ | YM junction piece |
| 7 | $D(R^{2}K^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $D(R^{3})$ | $0$ | $0$ | reflection of incident field |
| 7 | $D^{2}(GF^{2})$ | $0$ | $0$ | reflection of incident field |
| 7 | $D^{2}(G^{5})$ | $0$ | $0$ | reflection of incident field |
| 7 | $D^{2}(G^{4}K)$ | $1.30\times10^{-29}$ | $2.72\times10^{-25}$ | YM junction piece |
| 7 | $D^{2}(G^{3}K^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $D^{2}(G^{2}K^{3})$ | $7.25\times10^{-48}$ | $6.98\times10^{-44}$ | YM junction piece |
| 7 | $D^{2}(GK^{4})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $D^{2}(KF^{2})$ | $2.72\times10^{-25}$ | $3.37\times10^{-23}$ | YM junction piece |
| 7 | $D^{2}(K^{5})$ | $1.33\times10^{-69}$ | $1.77\times10^{-66}$ | YM junction piece |
| 7 | $D^{2}(RG^{3})$ | $0$ | $0$ | reflection of incident field |
| 7 | $D^{2}(RG^{2}K)$ | $1.87\times10^{-24}$ | $8.25\times10^{-21}$ | YM junction piece |
| 7 | $D^{2}(RGK^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $D^{2}(RK^{3})$ | $1.04\times10^{-42}$ | $1.38\times10^{-39}$ | YM junction piece |
| 7 | $D^{2}(R^{2}G)$ | $0$ | $0$ | reflection of incident field |
| 7 | $D^{2}(R^{2}K)$ | $1.54\times10^{-19}$ | $2.04\times10^{-16}$ | YM junction piece |
| 7 | $D^{3}(F^{2})$ | $0$ | $0$ | reflection of incident field |
| 7 | $D^{3}(G^{4})$ | $0$ | $0$ | reflection of incident field |
| 7 | $D^{3}(G^{3}K)$ | $8.44\times10^{-25}$ | $1.20\times10^{-20}$ | YM junction piece |
| 7 | $D^{3}(G^{2}K^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $D^{3}(GK^{3})$ | $4.67\times10^{-43}$ | $3.05\times10^{-39}$ | YM junction piece |
| 7 | $D^{3}(K^{4})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $D^{3}(RG^{2})$ | $0$ | $0$ | reflection of incident field |
| 7 | $D^{3}(RGK)$ | $1.66\times10^{-19}$ | $4.52\times10^{-16}$ | YM junction piece |
| 7 | $D^{3}(RK^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $D^{3}(R^{2})$ | $0$ | $0$ | reflection of incident field |
| 7 | $D^{4}(G^{3})$ | $0$ | $0$ | reflection of incident field |
| 7 | $D^{4}(G^{2}K)$ | $7.47\times10^{-20}$ | $7.20\times10^{-16}$ | YM junction piece |
| 7 | $D^{4}(GK^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $D^{4}(K^{3})$ | $7.44\times10^{-43}$ | $2.99\times10^{-40}$ | YM junction piece |
| 7 | $D^{4}(RG)$ | $0$ | $0$ | reflection of incident field |
| 7 | $D^{4}(RK)$ | $1.81\times10^{-14}$ | $7.25\times10^{-12}$ | YM junction piece |
| 7 | $D^{5}(G^{2})$ | $0$ | $0$ | reflection of incident field |
| 7 | $D^{5}(GK)$ | $8.18\times10^{-15}$ | $1.61\times10^{-11}$ | YM junction piece |
| 7 | $D^{5}(K^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 7 | $D^{5}(R)$ | $0$ | $0$ | reflection of incident field |
| 7 | $D^{6}(G)$ | $0$ | $0$ | reflection of incident field |
| 7 | $D^{6}(K)$ | $0$ | $0$ | YM junction piece. total tangent divergence |
| 8 | $F^{4}$ | $1.56\times10^{-14}$ | $2.49\times10^{-13}$ |  |
| 8 | $G^{2}F^{3}$ | $0$ | $0$ | Cartan color |
| 8 | $G^{4}F^{2}$ | $1.23\times10^{-24}$ | $2.83\times10^{-21}$ |  |
| 8 | $G^{8}$ | $1.31\times10^{-34}$ | $4.32\times10^{-29}$ |  |
| 8 | $G^{7}K$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $G^{6}K^{2}$ | $7.78\times10^{-52}$ | $1.19\times10^{-46}$ | YM junction piece |
| 8 | $G^{5}K^{3}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $G^{4}K^{4}$ | $5.86\times10^{-69}$ | $4.09\times10^{-64}$ | YM junction piece |
| 8 | $G^{3}KF^{2}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $G^{3}K^{5}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $G^{2}K^{2}F^{2}$ | $9.26\times10^{-42}$ | $9.78\times10^{-39}$ | YM junction piece |
| 8 | $G^{2}K^{6}$ | $4.55\times10^{-86}$ | $1.46\times10^{-81}$ | YM junction piece |
| 8 | $GKF^{3}$ | $0$ | $0$ | YM junction piece. Cartan color |
| 8 | $GK^{3}F^{2}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $GK^{7}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $K^{2}F^{3}$ | $0$ | $0$ | YM junction piece. Cartan color |
| 8 | $K^{4}F^{2}$ | $7.18\times10^{-59}$ | $3.48\times10^{-56}$ | YM junction piece |
| 8 | $K^{8}$ | $3.57\times10^{-103}$ | $5.23\times10^{-99}$ | YM junction piece |
| 8 | $RF^{3}$ | $0$ | $0$ | Cartan color |
| 8 | $RG^{2}F^{2}$ | $9.85\times10^{-23}$ | $1.04\times10^{-19}$ |  |
| 8 | $RG^{6}$ | $1.23\times10^{-30}$ | $1.86\times10^{-25}$ |  |
| 8 | $RG^{5}K$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $RG^{4}K^{2}$ | $6.49\times10^{-49}$ | $4.52\times10^{-44}$ | YM junction piece |
| 8 | $RG^{3}K^{3}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $RG^{2}K^{4}$ | $4.83\times10^{-67}$ | $1.55\times10^{-62}$ | YM junction piece |
| 8 | $RGKF^{2}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $RGK^{5}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $RK^{2}F^{2}$ | $1.84\times10^{-40}$ | $8.87\times10^{-38}$ | YM junction piece |
| 8 | $RK^{6}$ | $9.17\times10^{-85}$ | $1.35\times10^{-80}$ | YM junction piece |
| 8 | $R^{2}F^{2}$ | $4.58\times10^{-18}$ | $2.22\times10^{-15}$ |  |
| 8 | $R^{2}G^{4}$ | $7.48\times10^{-26}$ | $5.21\times10^{-21}$ |  |
| 8 | $R^{2}G^{3}K$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $R^{2}G^{2}K^{2}$ | $3.80\times10^{-44}$ | $1.22\times10^{-39}$ | YM junction piece |
| 8 | $R^{2}GK^{3}$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $R^{2}K^{4}$ | $2.23\times10^{-62}$ | $3.26\times10^{-58}$ | YM junction piece |
| 8 | $R^{3}G^{2}$ | $7.61\times10^{-21}$ | $2.44\times10^{-16}$ |  |
| 8 | $R^{3}GK$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $R^{3}K^{2}$ | $4.45\times10^{-39}$ | $6.52\times10^{-35}$ | YM junction piece |
| 8 | $R^{4}$ | $1.35\times10^{-15}$ | $1.97\times10^{-11}$ |  |
| 8 | $D(GF^{3})$ | $0$ | $0$ | Cartan color |
| 8 | $D(G^{3}F^{2})$ | $4.79\times10^{-23}$ | $7.47\times10^{-20}$ |  |
| 8 | $D(G^{7})$ | $5.53\times10^{-31}$ | $1.25\times10^{-25}$ |  |
| 8 | $D(G^{6}K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D(G^{5}K^{2})$ | $2.96\times10^{-49}$ | $3.05\times10^{-44}$ | YM junction piece |
| 8 | $D(G^{4}K^{3})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D(G^{3}K^{4})$ | $2.35\times10^{-67}$ | $1.11\times10^{-62}$ | YM junction piece |
| 8 | $D(G^{2}KF^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D(G^{2}K^{5})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D(GK^{2}F^{2})$ | $1.09\times10^{-40}$ | $7.75\times10^{-38}$ | YM junction piece |
| 8 | $D(GK^{6})$ | $5.40\times10^{-85}$ | $1.17\times10^{-80}$ | YM junction piece |
| 8 | $D(KF^{3})$ | $0$ | $0$ | YM junction piece. Cartan color |
| 8 | $D(K^{3}F^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D(K^{7})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D(RGF^{2})$ | $3.57\times10^{-18}$ | $1.48\times10^{-15}$ |  |
| 8 | $D(RG^{5})$ | $6.24\times10^{-26}$ | $3.49\times10^{-21}$ |  |
| 8 | $D(RG^{4}K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D(RG^{3}K^{2})$ | $3.06\times10^{-44}$ | $8.11\times10^{-40}$ | YM junction piece |
| 8 | $D(RG^{2}K^{3})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D(RGK^{4})$ | $1.74\times10^{-62}$ | $2.18\times10^{-58}$ | YM junction piece |
| 8 | $D(RKF^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D(RK^{5})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D(R^{2}G^{3})$ | $4.05\times10^{-21}$ | $1.63\times10^{-16}$ |  |
| 8 | $D(R^{2}G^{2}K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D(R^{2}GK^{2})$ | $2.02\times10^{-39}$ | $4.36\times10^{-35}$ | YM junction piece |
| 8 | $D(R^{2}K^{3})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D(R^{3}G)$ | $6.07\times10^{-16}$ | $1.32\times10^{-11}$ |  |
| 8 | $D(R^{3}K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{2}(F^{3})$ | $0$ | $0$ | Cartan color |
| 8 | $D^{2}(G^{2}F^{2})$ | $1.62\times10^{-18}$ | $1.71\times10^{-15}$ |  |
| 8 | $D^{2}(G^{6})$ | $2.83\times10^{-26}$ | $4.29\times10^{-21}$ |  |
| 8 | $D^{2}(G^{5}K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{2}(G^{4}K^{2})$ | $1.39\times10^{-44}$ | $9.64\times10^{-40}$ | YM junction piece |
| 8 | $D^{2}(G^{3}K^{3})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{2}(G^{2}K^{4})$ | $7.84\times10^{-63}$ | $2.51\times10^{-58}$ | YM junction piece |
| 8 | $D^{2}(GKF^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{2}(GK^{5})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{2}(K^{2}F^{2})$ | $2.87\times10^{-40}$ | $1.19\times10^{-37}$ | YM junction piece |
| 8 | $D^{2}(K^{6})$ | $1.44\times10^{-84}$ | $6.33\times10^{-81}$ | YM junction piece |
| 8 | $D^{2}(RF^{2})$ | $2.34\times10^{-13}$ | $3.41\times10^{-11}$ |  |
| 8 | $D^{2}(RG^{4})$ | $4.01\times10^{-21}$ | $1.28\times10^{-16}$ |  |
| 8 | $D^{2}(RG^{3}K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{2}(RG^{2}K^{2})$ | $1.99\times10^{-39}$ | $2.91\times10^{-35}$ | YM junction piece |
| 8 | $D^{2}(RGK^{3})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{2}(RK^{4})$ | $1.12\times10^{-57}$ | $4.91\times10^{-54}$ | YM junction piece |
| 8 | $D^{2}(R^{2}G^{2})$ | $2.98\times10^{-16}$ | $8.77\times10^{-12}$ |  |
| 8 | $D^{2}(R^{2}GK)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{2}(R^{2}K^{2})$ | $1.62\times10^{-34}$ | $7.14\times10^{-31}$ | YM junction piece |
| 8 | $D^{2}(R^{3})$ | $4.06\times10^{-11}$ | $1.80\times10^{-7}$ |  |
| 8 | $D^{3}(GF^{2})$ | $1.06\times10^{-13}$ | $7.54\times10^{-11}$ |  |
| 8 | $D^{3}(G^{5})$ | $1.82\times10^{-21}$ | $1.87\times10^{-16}$ |  |
| 8 | $D^{3}(G^{4}K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{3}(G^{3}K^{2})$ | $8.97\times10^{-40}$ | $4.24\times10^{-35}$ | YM junction piece |
| 8 | $D^{3}(G^{2}K^{3})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{3}(GK^{4})$ | $5.04\times10^{-58}$ | $1.09\times10^{-53}$ | YM junction piece |
| 8 | $D^{3}(KF^{2})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{3}(K^{5})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{3}(RG^{3})$ | $3.51\times10^{-16}$ | $6.36\times10^{-12}$ |  |
| 8 | $D^{3}(RG^{2}K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{3}(RGK^{2})$ | $1.75\times10^{-34}$ | $1.59\times10^{-30}$ | YM junction piece |
| 8 | $D^{3}(RK^{3})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{3}(R^{2}G)$ | $3.07\times10^{-11}$ | $3.98\times10^{-7}$ |  |
| 8 | $D^{3}(R^{2}K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{4}(F^{2})$ | $1.35\times10^{-13}$ | $1.97\times10^{-11}$ |  |
| 8 | $D^{4}(G^{4})$ | $1.59\times10^{-16}$ | $1.11\times10^{-11}$ |  |
| 8 | $D^{4}(G^{3}K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{4}(G^{2}K^{2})$ | $7.89\times10^{-35}$ | $2.52\times10^{-30}$ | YM junction piece |
| 8 | $D^{4}(GK^{3})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{4}(K^{4})$ | $8.02\times10^{-58}$ | $1.07\times10^{-54}$ | YM junction piece |
| 8 | $D^{4}(RG^{2})$ | $3.72\times10^{-11}$ | $4.43\times10^{-7}$ |  |
| 8 | $D^{4}(RGK)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{4}(RK^{2})$ | $1.90\times10^{-29}$ | $2.52\times10^{-26}$ | YM junction piece |
| 8 | $D^{4}(R^{2})$ | $3.83\times10^{-6}$ | $5.09\times10^{-3}$ |  |
| 8 | $D^{5}(G^{3})$ | $1.69\times10^{-11}$ | $2.96\times10^{-7}$ |  |
| 8 | $D^{5}(G^{2}K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{5}(GK^{2})$ | $8.57\times10^{-30}$ | $5.59\times10^{-26}$ | YM junction piece |
| 8 | $D^{5}(K^{3})$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{5}(RG)$ | $4.69\times10^{-6}$ | $1.13\times10^{-2}$ |  |
| 8 | $D^{5}(RK)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{6}(G^{2})$ | $2.13\times10^{-6}$ | $2.05\times10^{-2}$ |  |
| 8 | $D^{6}(GK)$ | $0$ | $0$ | YM junction piece. reflection of incident field |
| 8 | $D^{6}(K^{2})$ | $7.16\times10^{-30}$ | $2.88\times10^{-27}$ | YM junction piece |
| 8 | $D^{6}(R)$ | $6.95\times10^{-1}$ | $2.79\times10^{2}$ |  |
| 8 | $D^{7}(G)$ | $3.15\times10^{-1}$ | $6.18\times10^{2}$ |  |
| 8 | $D^{7}(K)$ | $0$ | $0$ | YM junction piece. reflection of incident field |

## Write out the indices

[operators.py](operators.py) uses only Python's standard library. The default prints products. With the indices option it expands the given product into literal contractions. The list includes equivalent permutations and zeros. Index names starting with t and n distinguish tangent and normal indices, and a literal n on the HW wall is the unit normal. Repeated labels use the appropriate metric. The color factors after the tensors give the singlet projection in order of the $F$'s. With four adjoints, take the three pairwise products of Killing forms and two products of structure constants, using Jacobi for the third. Products of two volume forms reduce to metrics.

    python operators.py wall 4 --indices RHH
    python operators.py bulk 8 --indices RRGG --limit 20
    python operators.py plane 4 --indices RR --limit 20

The last option limits printing. Scanning the complete unreduced output for large products is unnecessary for using the tables.
