# What changes when the fields move?

At the matched profiles a loop measures the energy of the fields already present. In the force, one of those fields can be replaced by a wave. In the Hessian, **both** can be replaced. Two short waves can have opposite momenta even on a constant background. Weak background fields therefore justify some suppressions in the value that cannot be used in the Hessian.

**Result.** With the joint estimates in this guide the shift is at most 279 ppm against 405 available. The original-sector long-wave restoring coefficient is at least 0.4732. The joint comparison including all neutral waves retains at least 0.030 per unit total squared displacement, conditional on the uniform short-wave estimates in [part 8](Additional-modes.md).

**Status.** The EFT argument already includes these mixed variations. The [assumptions and estimates](Assumptions.md) explain how physical matching and ordinary power counting lead to the sizes used in the comparison. The formulas and checks here illustrate that reasoning and distinguish it from a microscopic determination of the interactions.

## 1. Which potential and which variations?

Use the twist-four sector of part 1. Keep all periods and identifications fixed. Use the fixed soft axis $[-0.13,0.18]$, the nine orthogonal metric coordinates in a ball of radius $0.050$, and $|\beta|\le0.35$. At every mean point repeat the localization and flux fit. The test of the mean directions is by positive energy and boundary comparison. It requires a **uniform value estimate** there, without a lower bound on the corrected homogeneous Hessian.

At fixed means differentiate the **pre-constraint** total energy $F=N/I^2$ of [classical note 1](Classical.md). Vary the gauge-fixed metric and four-form, the wall connection with its induced change of tangential three-form, and the external warp independently. Pull boundary data back to a common domain by extending the Chern–Simons variation into the bulk (classical note 3). Keep the second derivative of this extension, including its quadratic connection term. In the source neighborhoods vary the regular incident fields, preserving the matched monopole. The additional warp variable $p$ multiplies the reference warp variable by $1+p$ with its constant redundancy removed. The total is stationary, locally maximal in $p$. For physical tangent directions $a,b$ its constrained Hessian is

$$F^{\rm red}_{ab}=F_{ab}-F_{ap}(F_{pp})^{-1}F_{pb}.$$

This follows by differentiating $F_p=0$. Use the **total** $F_{pp}$ at the stationary warp. The correction in this formula is positive semidefinite if the warp block stays negative. Eliminating a stable physical block has the opposite effect. A separate warp solve for each loop would miss cross terms. For any numerator term $N$ keep all four terms

$$ (N I^{-2})_{ab}=N_{ab}I^{-2}-2(N_a I_b+N_b I_a)I^{-3}-2NI_{ab}I^{-3}+6NI_a I_b I^{-4}. $$

**Units.** Work in eleven-dimensional Planck lengths. Strip the same mean volume factor from all energies and let $D$ be the absolute homogeneous Casimir magnitude at the current means. The positive reference gradient form in part 4 assigns one unit of displacement to a change costing $10^{-6}D$. Use its positive norm also for the independent, negative-sign warp. Write $u$ for the joint bulk and warp size, $r$ for wall size. For a correction $E$, use

$$ j[a]=10^6 E_a/D,\qquad Q[a,b]=10^6 E_{ab}/(2D). $$

Both directions have unit gradient norm. The cross term in the quadratic energy is $2 Q[a,b]$. A force cap is a dual norm over simultaneous variations, including their polarizations. A cost is a bound on the adverse quadratic coefficient or the norm of a mixed block. Applying the cap to each Fourier mode separately and summing would give a different test.


For the original, fibre-independent profiles, separate transverse momenta at 0.12 and test short propagation to 0.36, matching higher momenta locally. Use $(u_L,r_L,u_H,r_H)\le(6.70,1.60,7,0.85)$ componentwise. In units of $\sqrt D$ these bounds are divided by 1000. A fixed reference truncation at 0.12 and a smaller displacement range are used only in the [independent classical calculation](independent/reader12/section.md). It holds Casimir homogeneous and cannot verify the following loop tests.

| Entry of the [table](EFT-inputs.csv) | Where the estimate is needed |
| --- | --- |
| Value, long bulk slope | At the localized starting profiles throughout the mean well. The deep infrared contribution may be estimated at continuing stationary profiles. |
| Short bulk slope | At the start for local wall and core terms, then integrate the long–short coupling along the long displacement. For loops include the change across the tested region. Unwrapped terms may use zero regular short displacement if the short response covers the rest. |
| Both wall slopes | Across the displacement region. This already pays for the variation of these slopes. |
| Long–long costs | Throughout. In bulk, bound the decrease on physical directions and the increase on warp directions. Physical–warp terms cancel in the real quadratic pairing with the sign-reversed gradient. |
| Long–short costs | Throughout. Use full block norms including physical–warp terms, and the mixed entry in both bulk–wall orders. |
| Short–short response | Use two distinct estimates in section 4 below. |

Part 8 tests additional neutral modes with wrapped momentum, other polarizations, charged fields and kinetic signs. The costs and norms there are separate. A sector with vanishing linear force still needs a quadratic test.

## 2. Higher loops and the 69 ppm estimate

**What can be differentiated?** Use canonically normalized fluctuations on a fixed domain. Let $S_n$ be degree $n$ of the Euclidean gauge-fixed action, with the factorial included. For connected, one-particle-irreducible vacuum graphs the two-loop term is

$$\Gamma_2=\langle S_4\rangle_0-\tfrac12\langle S_3S_3\rangle_{0,{\rm 1PI}}+\Gamma_{\rm ct}.$$

For real bosons the contractions are $V_{ijkl}G_{ij}G_{kl}/8 - V_{ijk}V_{lmn}G_{il}G_{jm}G_{kn}/12$, with vertices the unscaled functional derivatives. Indices include integrations. Use the graded Wick rule for fermions and ghosts. Exclude two one-point functions joined by a single line. That exchange is generated when the profiles relax. For a full propagator $G=O^{-1}$ on the projected, invertible space,

$$G_a=-GO_aG,\qquad G_{ab}=GO_aGO_bG+GO_bGO_aG-GO_{ab}G.$$

Differentiate **every** exterior vertex, propagator, lift, measure and divisor. For example the mixed derivative of a product is the sum with both derivatives on one factor plus the sum over all ordered pairs of distinct factors. This includes a metric probe on one arm and a gauge or warp probe on another. For a finite proper-time integral differentiate the kernel before integrating. With $H(t)=\exp(-tO)$ and convolution in time denoted by $*$,

$$H_a=-H*O_a H,\qquad H_{ab}=H*O_a H*O_b H+H*O_b H*O_a H-H*O_{ab}H.$$

Here $H*O_a H$ integrates $H(t-s)O_a H(s)$ from zero to $t$. Replacing every full inverse in the inverse rule by a truncated inverse loses the endpoint terms.


**One important cancellation.** On the periodic wall take the common scalar propagator with gauge parallel transport. Temporarily omit derivatives of frames and insertions of background field strengths. The vector vertices follow by expanding $\frac14(D_m a_n-D_n a_m+\lambda_b[a_m,a_n])^2$. The vector cubic pair has numerator $-(d-1)\sum_{i<j}(p_i-p_j)^2/12$. The ghost and Majorana–Weyl pairs have coefficients $-1/2$ and $32$ on $p_i\cdot p_j$ respectively, with the latter from the contracted gamma matrices. Use $\sum p_i=0$ and symmetrize the lines. Then $\sum_{i<j}(p_i-p_j)^2=3\sum p_i^2$, and the average dot product of two distinct legs is $-\sum p_i^2/6$. Each squared momentum cancels a pole, leaving the two-propagator contact integral. Add the vector quartic. The four coefficients are

$$d(d-1)/4-3(d-1)/4+1/4-16=0\qquad(d=10).$$

Thus varying just the common orbital kernel once or twice gives zero as well. In a varying frame commuting a derivative through a propagator leaves $[D,G]=G[O,D]G$. Those terms, connection and vertex variations, relative spin transport, wall pressure and endpoint terms survive. A probe can itself supply the field strength. Do not apply the cancellation across different spin boundary conditions or discard a term with two such probes.

**Subtraction.** Regulate the multiplet together. Combine the contact and exchange terms before splitting the time range. For a shrinking subgraph expand in external momenta and incident fields. Assign analytic local terms to the corresponding matched bulk, wall or plane operator once, including its first and second variations. Keep finite images and massless cuts. A reflected short path can generate a wall-local term even in a bulk graph. A term proportional to a leading equation of motion can only be removed by a field redefinition with the induced changes to the boundary and other operators. This is a power-counting prescription. A finite choice of all renormalized local coefficients is not fixed by this subtraction.

**Momentum and tensor estimates.** [Interaction note 2](Physical.md) gives the relative-position Gaussian, color and polarization factors, tensor estimates and the subtracted two-pole moment $1/840$. For the three lines let $A$ denote the positive exponent in that Gaussian. The frozen orbital part contributes $A_a A_b-A_{ab}$ times the kernel to the mixed derivative. The script tests this on an actual pair of image translations, with two independent trace-free length strains. This example isolates the length dependence.

For separated periodic wall lines, illustrative residual powers are $C+L^2+LC+L S_M$. Here $L$ measures connection and magnetic area, $C$ curvature insertions, and $S_M$ the change of the principal metric operator. A connection costs a length of order $\sqrt t$, a curvature or magnetic area costs $t$. Include derivatives on the probes and the coherent normal counts 7 or 23 for the two bands. For shrinking pairs use the **transferred** momentum. In particular a wall can absorb normal momentum even with a very soft incoming winding. After subtraction the wall return has a relative $p^6\log p^2$ term and a wall–bulk return can cost $|p|^9$. Using only the winding momentum here would underprice the short bulk force.


**Where the entries come from.** The following are rounded joint power estimates. The subdivisions show where accuracy matters. They are not independent inequalities on individual diagrams. The slopes in each pair are bulk and wall. The cost triples below are bulk, wall and mixed.

| Diagrams with wall lines | ppm | Long slopes | Short slopes |
| --- | ---: | --- | --- |
| Separated | 21 | 0.38, 0.35 | 0.13, 0.06 |
| Shrinking subgraphs | 9 | 0.15, 0.08 | 0.40, 0.074 |
| Remaining room for harder momenta, phase uncertainty and later orders | 5 | 0.09, 0.04 | 0.06, 0.016 |
| Total | 35 | 0.62, 0.47 | 0.59, 0.15 |

For scale, increasing the Gaussian width factor from 1.11 to 1.15 and increasing weights on long propagation changes representative separated estimates from 15 to 21 ppm. Long–long costs go from $(0.006,0.010,0.006)$ to $(0.008,0.019,0.009)$ and mixed-band costs from roughly 0.002–0.005 to 0.004–0.011. In the broader test the long wall slope is about 0.38, which takes 0.03 from the 0.04 room above. These tests explain the importance of the gauge slope. The remaining room is a choice. It is not an independently computed graph.

For pure bulk lines the separated estimate ranges from 14 to 21 ppm, with long bulk slope 0.19–0.27, short bulk slope about 0.0005 and representative long cost 0.0013. The reflected and coincident estimate uses up to 13 ppm, about 0.20 in long bulk slope, 0.16 in short bulk slope and order 0.002 in long cost. Wall dependence enters via the extension or boundary interactions. Thus the central **long** force comes largely from separated paths and the **short** force from momentum transfer. The residual cost and wall entries below allow for less certain polarizations, different momenta and later orders.

| Joint estimate | ppm | Long slopes | Short slopes | Long costs | Long–short costs |
| --- | ---: | --- | --- | --- | --- |
| With wall lines | 35 | .62, .47 | .59, .15 | .018, .026, .019 | .021, .016, .019 |
| Bulk only | 34 | .53, .021 | .18, .013 | .008, .002, .003 | .005, .001, .002 |
| Sum before rounding | 69 | 1.15, .491 | .77, .163 | .026, .028, .022 | .026, .017, .021 |

**Which estimates are supplied to the numerical comparison?** The code checks the cancellation, the scalar example, the additions and the effect on the conclusion. The [worked 69 ppm calculation](Higher.md) integrates representative power estimates with one and two variations and compares them with the original estimates. It specifies which weights are common to a diagram and which depend on the propagator. In particular the residual mixed costs and the effects of repeated scattering are estimates. Neither the value 69 nor a single power of the cutoff implies those entries. The test below uses .491 and .163 instead of rounding them down. The 279 ppm conclusion is unchanged.


## 3. Bulk one loop beyond straight reflection

Write $O$ for the coupled quadratic operator, including the projections and boundary conditions. With statistics, multiplicities and ghosts in the supertrace, the real one-loop potential contains $\frac12{\rm STr}\log O$. Its mixed variation contains

$$\tfrac12{\rm STr}\{ GO_{ab}-GO_aGO_b\}.$$

The first term includes second derivatives of the connection, endomorphism and boundary lift. Dropping it can spoil cancellations. Use the finite-time rule in section 2 when separating long propagation. For a Laplace-type operator write $O=-\nabla^2+E$ with the covariant metric divergence understood. A variation changes the principal metric, the connection in $\nabla$, and the algebraic potential $E$. Along an arc a transport derivative inserts a connection between the two parallel transports. The second derivative inserts both orderings and the second derivative of that connection. The same rule applies to an endpoint or localized interaction.

**Path length.** For thermal fibre and base displacements $d_f,d_b$ the slowly varying approximation to a single image before Einstein normalization is proportional to

$$- (1+p)^2 K^{5/2}\, A^{-11/2},\qquad A=|d_f+\zeta d_b|_m^2+K|d_b|_\gamma^2.$$

Here $m,\gamma$ are the fibre and base metrics before the displayed warp factors and $\zeta$ is the fibre connection. For the magnitude $f$, set $l=2\log(1+p)+(5/2)\log K-(11/2)\log A$. Then $f_{ab}/f=l_{ab}+l_a l_b$. The linear matched warp fluctuation averages to zero. The coefficient of its variance is $(15-110v+143v^2)/8$, with $v$ the base fraction of squared length at unit warp. The signed winding mean is below 0.77 in absolute value by `check_geometry.py`, costing at most $10^6(0.77)(0.00376)^2<11$ ppm.

**One varying leg.** Put $\xi=\sqrt{2.39\,10^{-6}}$ from the bound on $D/k^2$ in part 2. Work initially in $\sqrt D$ units. Rms bounds for strain, connection and $K$ are $(B,S,j)=\xi(\sqrt2,2.070,2.033)$ from the gradient and Bianchi tests. Put $b=(5-11v)/2$, $e=\sqrt{v(1-v)}$, $z=\sqrt{v^2+(1-v)^2}$. Bound the non-$p$ part of $|l_a|$ by $L=11Bz+11e S+|b|j$. Differentiating once more with respect to matched $K$ gives the estimate

$$\sqrt{(|b|L+11\sqrt2 e^2 B+(5.5 e^2+|b|)j+11ve S)^2+(2\xi b)^2}.$$

The last term allows an independent warp leg. Scanning $v$ gives 0.12534 or less. Multiply by the rms warp fluctuation 0.00376 and by 1000 for a force of order 0.472 in table units. With two varying legs the corresponding leading quadratic estimate in `orbital` is about 0.00126. These numbers precede changes in propagation and the Einstein divisor.


**Curved paths.** For two opposite kinetic insertions with wavevector $k$ at fractional separation $s$, completing the square gives $\exp[-s(1-s)t |k|^2]$ and a phase. Pair the two orientations and subtract the zero-momentum result already included in the path length. The surviving even term starts at $t|k|^2$. Use a generous scalar Gaussian moment $10(1+d^2/(4t))^3$ multiplying it. The 10 is a tensor and Gaussian power estimate. It allows for two shifted kinetic marks and the phase change. For an rms gradient on each leg the remaining heat moment follows by integrating $t^{-13/2}\exp[-d^2/(4Et)]$, with Gaussian broadening $E$ only in the numerator. Relative to the unbroadened determinant it is

$$\frac{10}{4}\frac{\sum d^{-9}}{\sum d^{-11}}\sum_{r=0}^3 {3\choose r}\frac{E^{9/2+r}\Gamma(9/2+r)}{\Gamma(11/2)}.$$

For the five-axis thermal winding sum of the leading potential, `all_means` bounds this ratio over the whole well. To bound it by $T$, sum the upper estimates of $(d^2-T)d^{-11}$. On each squared-length interval the maximum is at $11T/9$ clipped to the interval. For the omitted positive numerator integrate the lattice count from part 2 against $9r^{-10}dr$. The denominator needs no tail correction in this upper estimate.

The moment is below $6.04\,10^6$ at $E=1$ and $1.96\,10^7$ at $E=1.18$. For the matched principal metric $\sqrt g\,g^{-1}$ take a gradient scale $2.6\,10^{-7}$, allowing roughly twice the leading warp gradient size. The latter moment costs about 1.33 ppm at this scale. For variations replace one or both gradient factors by the corresponding probe gradients. Terms from varying the weights, Nil connection and spin are separate. This is a calculation of one scalar ingredient under a chosen distortion estimate.

**Spin and curvature.** Use de Donder graviton with two vector ghosts subtracted, the three-form with Lorenz weights $1,-2,3,-4$ for degrees 3 to 0, and the gamma-trace gravitino with supersymmetry and Nielsen–Kallosh ghosts. Ordinary translations have character $44+84-128=0$, thermal translations 256. A real trace of one skew transport generator against a symmetric involution vanishes. One curvature insertion can survive. For a unit section $ij$ and reflection signs $s_i$, the metric plus ghost and pseudoform traces add to

$$2+2s_i s_j+2(s_i+s_j)+(\prod s_k)(s_i+s_j)(e_2-2e_1+3),$$

where $e_r$ is elementary symmetric on the nine complementary signs. Spin gives zero for this curvature trace on the flips. For one, four and five flipped axes the result is respectively $-10,2,6$ times $R/2-\sum_{\rm flipped}{\rm Ric}_{ii}$, checked on every section. This identity removes a general independent Riemann insertion there. Two rotations, flux gradients, different spin transport and boundary stress still contribute.


**Sources and walls.** An insertion of a plane density sampled once costs its mean absolute charge density times $t$ before polarization and return factors. Two insertions instead require the propagator between the samples. A concentration near one plane cannot be treated by squaring the mean density. Match its isolated contribution and include the response to regular incident waves. Use the sampled-gradient and Green function tests of part 8 for scale. The wall magnetic trace begins at two powers of the background field and includes the group factor 30 and the normal density $4/Z$. Varying both factors removes the weak-field suppression. Differentiating the Fourier kernel in the normal direction gives the cubic phase polynomial in interaction note 2. Insert the phase consistently on the free polarization and ghost complex, including its induced boundary conditions.

**How much remains estimated?** The orbital, spin plus source, and reflection plus analytic estimates are respectively 19, 20 and 49 ppm, with 2 ppm extra room. For spin and curvature, characteristic insertion sizes are $\sqrt t$ times a connection or $t$ times an endomorphism. For scale, $K$ has rms second derivative of order $3\,10^{-9}$ at matching radius 16. Allow for repeated transport by increasing long-time weights. Representative spin and endpoint costs are about 13 ppm, bulk slopes 0.14 and 0.56, and long and mixed-band costs 0.0008 and 0.003. Allow about 6 ppm for paths meeting planes. A representative short slope of 0.22 for visits gives 0.78 with the 0.56 above, slightly more than the 0.74 subdivision in interaction note 2. The subdivision is a joint estimate, with no requirement to saturate both component examples. If treated as separate maxima they require rechecking the total. Section 5 tests an extra 0.04 explicitly.

The straight cubic phase accounts for less than 27 of the 49 ppm. Changes to the normal momentum, curved reflections, couplings to the incident form and higher boundary terms use the balance. The full loop slopes and mixed costs in the table remain joint estimates under ordinary matching, including the pressure and local counterterms. No sign identity for one curvature insertion bounds the remaining products of insertions.

## 4. What fixes the response of a plane?

Matching the charge and tension fixes the monopole. The isolated supersymmetric source has no required independent position or tensor multiplet. This motivates a regular low-energy response. It does not measure the response to tides in the compactification or exclude a lightly bound excitation there.

To illustrate the microscopic information represented by ordinary low-energy couplings, let $X$ collect incident flux, tidal curvature and derivatives after subtracting the monopole, in an orthonormal frame. One possible quadratic defect action is $\langle X,\Pi X\rangle/2$. Eliminating positive massive internal oscillators with coupling $B$ gives the illustrative static kernel

$$\Pi(k)=C(k)-B^\dagger(M^2+k^2)^{-1}B.$$

Here $k$ is momentum along the defect and normal derivatives enter through $X$ and the couplings. This parametrization is not a measured OM5 kernel. The Hessian contains $\langle X_a,\Pi X_b\rangle$ even at zero incident field. At nonzero field also include $X_{ab}$, both derivatives of $\Pi$ and the volume variations. A small mass or large residue can invalidate an ordinary derivative expansion. Neither the total flux through the link nor the cancellation of isolated self-energy fixes these quantities.


In [interaction note 1](Physical.md) an illustrative local response uses flux and tide coefficients 10 and 24 in tension units. In part 6 the incident-wave density and enhancement factors give a representative 0.0182 long stiffness loss, compared with the adopted 0.026. The value estimate of 4 ppm has a different origin. Both use regular scattering and ordinary Wilson coefficients. More incident momenta are available to short waves.

**Two collective properties.** Neither number below is an OM5 scattering measurement. Both include wall and bulk response and apply after the explicit slope and coupling terms have been counted.

1. **1.34 on the driven displacement.** Use the force and averaged long–short couplings of part 7. A further wall cost of 0.10 against 0.83 increases response by about 14%. For a plane use the coherent short mode count on one leg. The representative cost below 0.06 in interaction note 3 gives a force below $2(0.06)7=0.84$, about 10% of the short drive. If one third of the norm is in the upper band and that component grows by 60%, orthogonal addition gives $\sqrt{1+(1.6^2-1)/9}-1\simeq8.3\%$. Tangential momentum conservation at a uniform wall and evanescence from a distant source motivate a small fraction there. The fraction and the 60% are stress assumptions. Taking these increments together with a wall increment near the top of its 12–16% range motivates 34%. An exact product of independent worst cases is not assumed.
2. **1.80 on propagation between the relevant couplings.** A further variation can excite a different mixture of short momenta. Allow a larger effective inverse in the energy shift and the quadratic correction to the long waves. For example a loss of 0.35 from 0.83 gives $0.83/(0.83-0.35)=1.73$. A uniform signed restoring coefficient of $0.83/1.80=0.4611$ on a resolved short space would be a sufficient way of controlling the inverse in that norm. This illustration is stronger than the effective propagation estimate used here.

The displacement tests the actual force. The stiffness test also samples short propagation between other pairs of couplings. Estimate both under ordinary matching, including repeated scattering throughout the reached displacements. An anomalous pole with significant weight in these channels could invalidate the estimates. The argument requires no determination of the spectrum of the microscopic core.


## 5. How much room do the derivative estimates have?

Run `python check_off_shell.py`. This is an additional sensitivity exercise. [Section 4 of the assumptions guide](Assumptions.md) gives the joint test from the nominal EFT argument. The baseline here uses the unrounded higher-loop wall slopes. The result of each stress test holds unvaried inputs fixed, in particular the estimates for the **additional sectors**, unforced short waves and their mixing. These are tests of sufficient inequalities. Crossing a threshold does not diagnose an instability.

Let $\Lambda_{\rm short}=1.80/0.83$ and let $H$ be the full long–short coupling matrix. Its rows correspond to long bulk and wall, its columns to short bulk and wall. Define $v_i=\|H_{i,:}\|_2$. Part 7 uses the reduced comparison

$$H=\begin{pmatrix}.290&.0754\\.0863&.116\end{pmatrix},\qquad
g=\lambda_{\min}\left[\begin{pmatrix}.803&-.084\\-.084&.753\end{pmatrix}-\Lambda_{\rm short} vv^T\right].$$

**Restricted response.** The pairing estimate controls these subtractions even when the short propagator mixes polarizations. The nominal long coefficient is 0.473216 and the residual warp magnitude is 1.1563. We use the pairing estimate along the specified drives and at the displaced profiles. We separately assume the driven motion stays within the 1.34 allowances throughout turn-on, at each fixed long profile.

**Joint cost.** Part 8 uses the long block and the coupling H *before* any subtraction for short relaxation. Use the signed 0.28 floor on the original short space. Recompute the original four-by-four comparison when varying its entries. Keep the added-sector assumptions, the residual force caps and the three additional losses in part 8.3 fixed. No norm of the short response to an arbitrary long displacement is inferred from restricted inverse pairings.

**Scale the higher-loop derivative entries by 1.50.** Hold the 69 ppm value and the short response factors fixed. The reduced long coefficient is 0.419915, the largest displacement fraction is 0.974613 and the budget is 287 ppm. The joint coefficient in the conservative comparison now exceeds 0.02165. The nominal 0.030 test no longer applies. Because the initial residual force acts only on added fields, the two-sector inequality of [note E](Additional-modes.md#inputs-e) bounds the speed by 13.12, below 14. The inputs for propagation, measured in the same reference norms, must continue to hold over this range.

**Change one input at a time.** The 1.34 multiplier on motion would reach its first short displacement limit at about 1.491. Increasing the pairing multiplier alone from 1.80 to 1.825 exhausts the particular 0.47 bound on relaxed long waves. It leaves the all-wave comparison unchanged when its inputs are held fixed. Adding 0.04 to the short bulk slope in note 3 leaves the rounded total at 279 ppm. The printed thresholds describe the stated tests only.

**A larger short wall force.** The tests above use the original averaged classical couplings $(.0035,.037)$ and the .200 short gauge slope in the wall one-loop row. Their displacement fractions precede the motion induced by the additional neutral fields. The [single-insertion estimate](Short-packets.md) motivates .200. As a separate test take .280 for the entire slope in this row. The broad peak estimate alone would use .27651 of it. Omitted terms must still fit. The .28 short stiffness hypothesis is independent of this force estimate.

For the classical force at zero short displacement, integrate the mixed derivative from the matched point along the straight long displacement. In the positive majorant of `check_motion.py` a change of degree $k\ge1$ in the widths averages to $1/(k+1)\le1/2$ of its endpoint value. At long widths $(.00670,.00160)$ in $\sqrt D$ units the short wall column of the averaged half-Hessian is thus estimated by

$$ (.001,.001,.014)+\tfrac12(.001109395,.000488245,.014384326). $$

Combining the physical bulk and warp entries in quadrature gives .001991212. The gauge entry is .021192163. Round up to .0020 and .0212 for this force alone. Keep the full matrix $H$, short mixing and both response estimates in their respective tests.

With wall one-loop slope $q$ and higher-loop slopes .491 and .163, the short gauge displacement including the additional neutral motion is bounded in this comparison by

$$ \frac{h}{.845}\left[\frac{.07+f(.332+q)}{2}+.0020\,u_L+.0212\,r_L+.014\cdot7\right]+.014. $$

The last .014 is the part 8 motion radius 14 converted to these displacement units. The .014 inside the bracket is the short bulk–wall coupling. Use $(u_L,r_L)=(6.70,1.60)$. The table factor $f$, displacement multiplier $h$ and propagation numerator are $(1,1.34,1.80)$ nominally and $(1.10,1.36,1.98)$ in the joint test of [Assumptions §4](Assumptions.md). The following displacement estimates include the reserve and are rounded to five decimal places.

| $q$ | Averaged couplings | Nominal | 10% test | Total ppm, nominal / 10% |
| --- | --- | ---: | ---: | ---: |
| .200 | .0035, .037 | .77780 | .83201 | 279 / 313 |
| .200 | .0020, .0212 | .72177 | .77515 | 279 / 313 |
| .280 | .0020, .0212 | .78521 | .84597 | 279 / 314 |

The last entry stays just inside .85. In the 10% test the long displacements with the reserve are independently below $(6.41,1.12)$. Substituting these gives .82865 at stationarity. With $q=.280$ the nominal short energy allowance increases from 19.76 to 19.81 ppm. In the 10% test the direct allowance including short adjustment exceeds 281 by .0026 ppm, giving $282+32=314$ after rounding up. Run `check_joint_estimates.py` for these substitutions. The added-sector, charged and kinetic inputs remain fixed.

**What remains to be estimated?** The [short-packet example](Short-packets.md) details representative local and loop effects. A full estimate for every polarization and every matched interaction is beyond this check.

## 6. How the pieces of the model fit together

The accompanying manuscript gives the geometry and physical theory. Parts 1–8 here follow the §5 comparison for that theory. They all use the same twist, flux choice and Casimir normalization. The table indicates where additional checks stop and where physical input begins.

| Question | Manuscript and reader | What the argument uses |
| --- | --- | --- |
| Which sector? | §2 and Appendix A | Fixed wall gluing, source charges, relative periods and flux integers. The [integral extension argument](Sector.md) constructs compatible shifted flux and link data and proves availability in the range needed for stability. |
| Where do the sources enter? | §3, Appendices D–E, parts 3–4 | The localized warp and magnetic field, matched tension, wall stress and gravitational boundary term. The classical Minkowski limit checks the cancellation. Probe evidence in Appendix E concerns the isolated defect. |
| What stabilizes the means? | §§1, 4–5, parts 1–2 | At fixed shape OM5 tension is the intermediate negative term. Along a size and shape change keeping the leading square small, Casimir dominates the intermediate power. Test the full well, not just either slice. |
| Can KK profiles move? | §5, Appendices B–C, parts 3–7 | Classical action and signed warp comparison, then the joint derivative estimates and inverse tests above. The independent two-derivative calculation checks only its specified sector and radius. |
| Can another mode destabilize the solution? | Appendix C, part 8 | Charged and neutral waves require additional uniform costs, residual wall stress and positive kinetic terms. Vanishing charge-sector force alone gives no stability result. Threshold response and nonperturbative lifting of protected flat fields are separate physical questions. |

**Fixed relative period.** Use the flat frame connection to label the sector. In the physical action the change to the Levi-Civita connection belongs among the wall corrections. On the homogeneous diagonal cycle with $x,y$ fixed, the connection pulls back to a multiple of one differential, so the gravitational Chern–Simons three-form vanishes there. On the Nil chain it need not vanish. Keeping the gauge connection fixed, the changes in $\int G_4/q$ and in half the sum of the two gravitational Chern–Simons periods, expressed in the common lower-wall coordinates, cancel in the relative period. This preserves the sector labels, including $g$ and the fractional shift. The [period lattice](Sector.md) explains how the argument accommodates the possible offsets. The [exact tuple calculation](Exact.md) fixes a representative for the specified wall. The pointwise field can change. Count its energy and variations once in the matched wall estimates. The code does not separately resolve that contribution throughout the displaced region.

**Additional charged waves.** Keep the pressure paired with the same covariant curl whose square supplies the positive Yang–Mills term. For the normalized curl size $y$, a stress loss $b y$ against $c y^2$ costs at most $b^2/(4c)$ if that entire positive term is available. For a mixed insertion on long and short waves use $2|xy|\le s x^2+y^2/s$ with $s>0$ and sum before testing the whole quadratic form. Such tests can be sharper than separate extreme estimates for each wave. The baseline in part 8 retains its stated pressure and combined interaction estimates. The sensitivity results in section 5 do not raise these limits.

