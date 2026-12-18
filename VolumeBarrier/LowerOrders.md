# Which corrections enter the volume barrier?

Run `python3 -B check_lower_orders.py` from the `VolumeBarrier` folder to reproduce the lower-order comparison in Section 5.6. The script evaluates the localized wall integrals, checks two ways to compute the winding correction, and solves again for the minimum and saddle with the matched cubic phase. The faster option `--saved` reads the supplied wall integrals. See the [expected output](lower-orders-output.txt).

The calculation answers two separate questions. How much does an interaction already present in the theory change the barrier? How sensitive is the barrier to a coefficient we have yet to determine? The largest wall reflection effect discussed here answers the first question.

## What we compare

At fixed flux let $B_0=V_{\rm ref}(s)-V_{\rm ref}(m)$, where $m$ and $s$ are the original minimum and saddle. If we add $cU$, the fractional slope is
$$
 S=\left.\frac{1}{B_0}\frac{dB}{dc}\right|_0=\frac{U(s)-U(m)}{B_0}.
$$
The displacements of the extrema multiply vanishing first derivatives. When we quote a finite change we solve for the displaced extrema. The [lowest barrier argument](LowestBarrier/Calculation.md) applies to $V_{\rm ref}$. The response calculation follows this particular saddle.

In the action we use $-c\,\mathcal O/(4\kappa_{11}^2 M_{\rm UV}^p)$ with the appropriate volume element. The derivative count $d$ assigns one to a derivative or $G_4$, two to curvature or a gauge field strength. The exponent $p$ is $d-2$ in the bulk, $d-1$ on the wall and $d+3$ on an OM5. The tables below take $M_{\rm UV}\ell_{11}=1$. For the same unit coefficient at another scale, multiply the slope by $(M_{\rm UV}\ell_{11})^{-p}$. A **matched** amplitude stays fixed under this change of units. Its dimensionless coefficient must be rescaled accordingly.

## Why the smooth bulk starts at eight derivatives

The two-derivative eleven-dimensional action fixes gravity, the form kinetic term and the Chern–Simons coupling. Local bulk interactions respect the 32 supercharges of the parent theory. Up to field redefinitions there is no independent curvature-squared or curvature-cubed correction. Supersymmetry forbids the corresponding changes of the on-shell graviton three-point vertex. The first new local four-particle interaction has eight powers of momentum and contains $R^4$ and related form interactions. See [Metsaev, after Eq. (4.28)](https://arxiv.org/pdf/hep-th/0410239#page=17), [Wang and Yin, Section 4.4](https://arxiv.org/abs/1505.05861) and the [eleven-dimensional amplitude](https://arxiv.org/abs/hep-th/9706175).

A path around a cycle can detect the fermion boundary condition. Its contribution to the effective potential is computed separately. Also, a smooth patch away from a source and a patch containing a wall or plane have different local symmetries. We must keep terms on the sources, including any induced when we redefine bulk fields.

At the minimum $a\ell_{11}\simeq |G_4|\ell_{11}\simeq3.6\times10^{-7}$ in the smooth geometry. Thus both four curvatures and eight flux factors give roughly $a^8$. With $\ell_{11}=1$, divide by $4(0.75)^6$ and by $B_0/M_4^2\simeq2.64\times10^{-20}$. The result is of order $10^{-32}$. Tensor contractions account for factors such as $(11/4)^2$ in the first row of the paper's table. [check_barrier.py](check_barrier.py) evaluates the two endpoints. Individual contractions illustrate the suppression. A matched invariant uses the sum with its actual coefficients.

## What enters at lower orders on the wall?

* **Two derivatives.** A term linear in normal momentum in the phase shifts the position of the reflecting surface. We absorb it in the measured length. For the curved wall the normal Einstein equation in a smooth classical collar gives
  $$
  \mathcal R+\tfrac12|\mathcal H|^2
  =(\operatorname{tr}\mathcal K)^2-\mathcal K_{ab}\mathcal K^{ab}
   +\tfrac12|G_{4,T}|^2 .
  $$
  Here $\mathcal H=\iota_nG_4$, $G_{4,T}$ is the tangential flux and $\mathcal K$ is the extrinsic curvature. Additional normal stress contributes if present. Using this relation on trial fields requires keeping the induced source and contact terms. In particular the separate intrinsic integrals in the first rows of [the raw table](survey/static-2200-12.csv) cannot be varied independently to estimate the physical shift.
* **Four derivatives.** The gauge kinetic and anomaly couplings are fixed. Curvature squared occurs on the wall. See [Moss, Section III](https://arxiv.org/abs/0810.1662) and [Green and Rudra](https://arxiv.org/abs/1604.00324). For a simple scale comparison the direct term $|\mathcal H|^4$ gives roughly $a^4/[Z(0.50)^3(B_0/M_4^2)]$ at the minimum, or about $2.5\times10^{-8}$. The factor $1/Z$ comes from the wall area per bulk volume $4/Z$ times the action factor $1/4$.
* **Six and eight derivatives.** Fixing the reflection of a single wave at a flat wall still allows interactions that start at three or more fields. For example $\mathcal R I$, where $I=\operatorname{tr}(F_{ab}F^{ab})/4$, gives $S=2.97\times10^{-12}$ at the Planck scale. The cubic gauge invariant vanishes for the Cartan background. The [classification](survey/Classification.md) gives the intrinsic contractions, their dependencies, and estimates for products of tensor norms. The [amplitude argument](survey/Amplitudes.md) explains which variations are independent.

## One interaction has two effects

Take $P=-D^aD_a$ on the wall and use
$$
 Q_j=\mathcal R_{abcd}P^j\mathcal R^{abcd}
 -\frac{2}{3!}(D_a\mathcal H_{bcd})P^j(D^a\mathcal H^{bcd}),\qquad j=0,1,2 .
$$
After the parity of each wave is removed the 16 preserved supercharges relate the reflected polarizations at an isolated flat wall. The pair above realizes their common quadratic coupling. Several nonlinear actions can give this same flat amplitude. Our direct calculation specifies the contractions explicitly so one can test other choices.

| $d$ | Curvature part of $S$ | Flux part of $S$ | Direct sum | Winding $S$ | Flat reflection input |
|---|---:|---:|---:|---:|---|
| 4 | $-2.67403946\times10^{-3}$ | $+2.67403773\times10^{-3}$ | $-1.73\times10^{-9}$ | $+3.77\times10^{-2}$ | Cubic phase fixed |
| 6 | $-7.78756503\times10^{-6}$ | $+7.78761171\times10^{-6}$ | $+4.67\times10^{-11}$ | $+7.11\times10^{-5}$ | Fifth power set to zero |
| 8 | $-5.70087215\times10^{-8}$ | $+5.70091798\times10^{-8}$ | $+4.58\times10^{-13}$ | $-3.66\times10^{-7}$ | Seventh power varied |

Each entry is a derivative per unit coefficient. The last column describes only what is fixed in flat reflection. The cubic and fifth-order winding slopes measure sensitivity to changing those inputs.

### Evaluating the interaction on the starting fields

For the linear plane profile $K=1+h$, the squared intrinsic Riemann tensor of one Fourier mode on the wall contributes $2|k|^4|h_k|^2$. The factor is $3(2/3)^2+6(1/3)^2$ from the metric strains transverse to the momentum. In the four directions along the wall transverse to the plane, $\mathcal H$ is the dual of $dh$ up to sign. Thus $|D\mathcal H|^2$ contributes $|k|^4|h_k|^2$. The two terms cancel, also after both acquire $|k|^{2j}$.

For the numbers in the table [paired.py](survey/paired.py) restores the nonlinear profile, twist and applied fields, in the rectangular array approximation of the paper. It integrates the two contractions with the same measure at each endpoint, using the unrounded values in the sum. The small remainder is specific to the displayed curved interaction. See [the two endpoint integrals](survey/paired-2200-12.csv) and [a different nonlinear example](survey/Wall-combination.md).

### Varying the same interaction to see how a wave reflects

The wave reaches a wall at $z=0$, with $z>0$ in the bulk. Suppress its time dependence. For normal incidence and an even graviton polarization the incident wave is $e^{-ikz}$, the reflected wave is $Ae^{ikz}$, and
$$
 y(0)=1+A,\qquad y'(0)=ik(A-1).
$$
Both parts of the boundary condition come from the coefficient of the same variation $\delta y(0)$.

1. The bulk action contains a normal gradient term proportional to $-\int_0^\infty (y')^2 dz/2$. Integration by parts in the variation gives $+y'(0)\delta y(0)$ at the lower limit. With no localized interaction this gives $y'(0)=0$, hence $A=1$. Each traveling wave has a normal derivative of order $k$. Their sum vanishes.
2. For a tangent transverse traceless wave at a flat wall the intrinsic Ricci tensor at linear order is $-D^aD_a y_{bc}/2$. The scalar curvature vanishes at this order. In the quadratic action, integrating by parts, Riemann squared equals four times Ricci squared minus scalar curvature squared. This follows by expanding the linearized Riemann tensors, or from the quadratic Gauss–Bonnet total derivative. With the same $P^j$ on the second tensor the identity still holds at flat quadratic order. The resulting term is $yP^{2+j}y$ with polarization indices contracted. The free bulk coefficient is $1/(8\kappa_{11}^2)$ and the action coefficient multiplying $-Q_j$ is $c_j^{\rm wall}/(4\kappa_{11}^2M_{\rm UV}^{3+2j})$. We write $c_w=c_2^{\rm wall}$. Both variations give a factor of two.
3. At normal incidence $P$ differentiates the time dependence and gives $-k^2$. More generally $k$ is the normal momentum, since the bulk wave is massless. Vanishing of the total surface variation gives
   $$
   ik(A-1)=\frac{2(-1)^jc_j^{\rm wall} k^{4+2j}}{M_{\rm UV}^{3+2j}}(1+A).
   $$
   Dividing by the one power of $k$ on the left explains why eight derivatives give a seventh power in the change of reflection. With $A=e^{2i\delta}$ we obtain $\Delta\delta=-2(-1)^jc_j^{\rm wall}(k/M_{\rm UV})^{3+2j}$ to first order about free reflection.

A virtual wave on a winding path is sensitive to this phase even when the direct background terms cancel. For the rough estimate only, use $k\sim2\pi/L$ for the shortest translation of length $L\simeq187$ in Planck units. Then $(k/0.50)^7$ is of order $10^{-8}$. The leading translation energy at the minimum has magnitude about $976 B_0$. This suggests a change on the scale of $10^{-5}B_0$. The explicit winding sum includes the full momentum distribution, numerical factors and the change at the saddle.

### From reflection to a change in the barrier

For each translated heat kernel in the paper, insert $(-\Delta_\parallel)^{2+j}/M_{\rm UV}^{3+2j}$ with the common prefactor $256\cdot8/Z$. See [the proper-time derivation](winding/Casimir-in-proper-time.md). If $n=2+j$, $b$ is the tangent displacement, $L$ the total displacement, and $x=L^2/(4\tau)$, the differentiated Gaussian has the factor
$$
 n!\,\tau^{-n} L_n^{(4)}\big(x|b|^2/L^2\big).
$$
The superscript 4 in this generalized Laguerre polynomial comes from the ten tangent dimensions. The script integrates each power using the gamma function and independently checks the reflection phase sum at **each** endpoint. This gives the last numerical column. See [the repeated reflection calculation](survey/Calculation.md) for the expansion in phase insertions.

* **Cubic.** In our outgoing convention the input $\delta=(\pi/4)(k\ell_{11})^3+\cdots$ corresponds to $c_0^{\rm wall}=-\pi/8$ in flat reflection at $M_{\rm UV}\ell_{11}=1$. Thus the fractional change from one insertion is $(-\pi/8)(0.03768324)=-0.0147982$. Keeping terms through the third power of this phase in the translation sum and solving again for the two stationary points gives $-0.0147502$, a **1.475% reduction**. This is the winding effect of a specified coupling. It is already among the effects estimated in Section 5.5. There the energy unit for ppm is $\mathcal D(\phi)$. Here we divide the difference of energies by $B_0$.
* **Fifth power.** Its coefficient is zero by the matching input. Supersymmetry relating polarizations alone does not set it to zero. The slope in the table is useful if that input changes.
* **Seventh power.** This is the first free analytic term in flat reflection under those inputs. At $M_{\rm UV}\ell_{11}=0.50$, multiply the unit slope by $2^7$. The result is $-4.69\times10^{-5}$, about **0.0047%** of the original barrier. Repeating at the extrema displaced by the cubic term, also keeping one mixed cubic and seventh-order insertion, gives $-4.65\times10^{-5}$. The large-coefficient merger study varies the single seventh-order insertion about the original potential.

## What about the frozen planes?

We hold the charge and tension fixed and remove the self field. For the isolated supersymmetric plane with no localized massless multiplet, subtract the exchanges fixed by the one-point couplings. A local two-derivative change of the pure metric response would reduce to the intrinsic Einstein term. This term responds differently to tangent and normal graviton polarizations. The 16 supercharges require a common forward response, ruling out this independent coefficient. The argument extending this to the form polarizations is in [Amplitudes, Section 2](survey/Amplitudes.md). In particular one should not treat the exploratory isolated $G_4^2$ entry as an independent flat supersymmetric response.

At four derivatives we test the tide due to the other sources. Adding the norms at the two endpoints gives $5.4391\times10^{-10}+6.6000\times10^{-11}$ for a unit contraction bounded by the squared curvature norm at $M_{\rm UV}\ell_{11}=1$. This is an upper estimate, with no cancellation assumed. See the plane row with product RR and no additional derivatives in [the integral table](survey/catalogue-2200-9.csv). The string orientifold calculations of [Garousi](https://arxiv.org/abs/hep-th/0611173) and [Robbins and Wang](https://arxiv.org/abs/1401.4180) illustrate related structures. We have used no string value for the unwrapped OM5 coefficient.

These comparisons isolate individual contributions. For the simultaneous stability test, including changes of the localized fields and the assumed sizes of unknown couplings, see Section 5.5 and Appendix C of the paper.
