# How do higher loops affect the stability test?

The 69 ppm is an estimate of the **value**. To find the force, replace a field or a propagator by its variation inside the loop. To find the stiffness, make two replacements or vary a vertex twice. The two perturbations can carry opposite, large momenta. In particular a wall can absorb normal momentum. The estimate of the short-wave force will therefore use a different part of the loop integral from the estimate of the energy.

See the [derivation of the boundary momentum factor and the short-wave test](Boundary.md).

**Reproduce this calculation.** Run `python check_two_loop.py --details` from the extracted folder. All formulas and normalizations used in the quadrature are in `two_loop.py`. The default checks include its shorter output. Each comparison below distinguishes the estimates used in the proof from a numerical reconstruction of their power counting. There are no fitted factors or external data. Section 4 explains how the estimate counts a propagator at the boundary. Section 6 shows the allowances in the final row and tests the effect of the larger separated integrals.

## 1. Start with the diagrams and the units

At fixed mean fields use the gauge-fixed metric, flux and wall variables with the warp variation still independent. Keep the periods fixed and include the wall lift and its second variation. Use the domain of [off-shell note 1](Offshell.md) and the matching assumptions in the [EFT guide](Assumptions.md). Work in eleven-dimensional Planck units.

The cubic pair has three propagators between two points. The quartic contact has two propagators returning to the same point. Use the connected irreducible contractions, multiplet cancellation and subtraction in [off-shell note 2](Offshell.md). The isolated analytic part of a shrinking subgraph belongs to the matched local couplings. Keep its massless nonanalytic part, finite images and reflected returns. Profiles relax separately, so exclude exchange between two induced one-point functions.

Write YY for two wall loops, BW for a bulk line meeting the wall loop and BB for two bulk loops. In the numerical columns use B, A, H, R for long bulk including warp, long wall, short bulk and short wall. A pair of column letters denotes a stiffness. The BB *column* is the long bulk stiffness for any diagram.

For a positive scalar loop weight $d\mu$ including division by the minimum leading Casimir magnitude, integrate a value weight $V$, a one-probe weight $J_i$ and a two-probe weight $C_{ij}$. The three results in table units are

$$10^6\int V\,d\mu,\qquad 10^3\int J_i\,d\mu,\qquad \int C_{ij}\,d\mu.$$

The probe formulas use gradients in units of $\sqrt D$. A table displacement unit costs $10^{-6}D$ so each variation brings $10^{-3}$. The quadratic coefficient already includes the Taylor factor $1/2$. The full cross term is twice the mixed coefficient. The positive weights estimate adverse magnitudes after the indicated cancellations. They are not signed loop amplitudes.


**Three lines.** Integrating the common endpoint separation completes a Gaussian square. Order the proper times as $t_0<t_1<t_2$, set $u=t_0/t_1$, $h=1+u(1+t_1/t_2)$ and $T_i=ht_i$. With $D_{ij}$ the relative image distances, the resulting scalar integral per ordering is

$$\frac{1}{(4\pi)^d}\int\frac{dT_1\,dT_2\,du}{(T_1 T_2)^{d/2}}\ T_1 h^{d/2-3} t_1^{-j}\exp\left[-\frac{D_{01}^2/T_1+D_{02}^2/T_2+uD_{12}^2/T_2}{4e}\right].$$

Here $t_1^{-j}$ estimates $2j$ numerator momenta after integration by parts on the shortest line. Sum six orderings. For a contact use two ordinary propagator measures with independent windings and the extra power $1/t_1+1/t_2$ for BW and BB. The normalization is divided by $D_{\min}=1.479\,10^{-17}$. With $w=4/187$, $\kappa^2=(2\pi)^8/2$, $\lambda_b^2=2(2\pi)^7$, use

| Graph | $d,j$ | Normalization before division | Tensor and moment factors, cubic pair / contact |
| --- | --- | --- | --- |
| YY | 10, 1 | $\kappa^2 w\lambda_b^2(30)(248)$ | 1200 / 80 |
| BW | 10, 2 | $\kappa^4 w(248)(256)$ | 11000 / 1200 |
| BB | 11, 2 | $\kappa^4(256)^2$ | 1500 / 1500 |

BW also has a normal Gaussian $2\exp[-d_z^2/(4et_b)]/\sqrt{4\pi t_b}$ on the bulk line. Count all three placements and both wall orderings. Include $1/u$ for a shortest bulk arc of nonzero height. The tensor factors are generous estimates. For example the wall vector numerator costs about 7–9 on unit longer momenta, fermions about 40 and a quadratic Gaussian moment about 13. BW allows about 20–25 times a fourth moment of 200–400. A bulk cubic tensor estimate 0.35 after polarization normalization costs about $0.35\times4(110+220+132)=647$ with the fourth moment and complex momenta. Use 1500 to allow for other terms and propagation. These factors are fixed before evaluating any force.

**Image sums.** The script sums one-dimensional Gaussians by Poisson transformation when this converges faster. Use the lengths in `wall_recipe.py`, the six residues of the tilted fibre lattice and the integer and half-integer vertical classes. A rotation in the four horizontal axes gives the averaged factor $(4\pi eT)^2/(XYUV)$. To concentrate two probes near its axis, use the square root $r$ of peak density divided by mean density, with a width allowance up to $6r$ on the shorter arc. For two rotations use peak density on the longer arc. The same averaging rule applies to normal reflections. Exclude the fixed-locus contact from the separated sums.


For the third distance on ordinary translations take the shortest possible value, typically 115. On YY opposite nearest translations take 230 and omit the identical pair. On BW use the height and thermal class to allow 0, 115 or 148. With a rotation drop the third-distance suppression. On BB allow 187 for equal normal orientations of the nearest tangent pair, or 230 for opposite tangent signs across normal orientations. These replacements estimate entire classes with a common short distance. They can overcount images. The exact choices are in `wall` and `bb`.

## 2. Turn the loop weights into forces and stiffnesses

The following are the differentiated power estimates for separated rays. Sum **each** elementary weight over all arcs before multiplying. This includes a derivative on one line and a derivative on a different one. For a gauge variation in BW use only its wall arcs. In each elementary weight set $y=\sqrt t$.

**Normalization.** The geometric comparison gives $\sqrt D\le s_0=6.325\,10^{-9}$. The bulk gradient at the wall can collect $N_z=7,23$ normal harmonics coherently at momentum limits $b=0.12,0.36$. Use $g_b=8s_0\sqrt{N_z}$, where 8 allows for the conversion from the reference gradient to fields. Here the subscript on $g_b$ denotes a band. For a wall variation use $G=s_0/\sqrt{\pi/209}$ from the wall gradient coefficient. Color contractions use $c=\sqrt{30/248}$. This gives $g_b=(1.339,2.427)\,10^{-7}$ and $G=5.159\,10^{-8}$. The long and short excursion sizes used in estimating rough background changes are $w_b=.014,.007$ in $\sqrt D$ units. The first deliberately exceeds the nominal long radius.

**What survives the wall cancellation?** Common propagation cancels in the periodic multiplet. For the leading smooth field strengths a single insertion vanishes on frozen translations by antisymmetry or because the short translations carry no $x$ momentum. A rough gradient can contribute already at first order. Count a smooth connection and magnetic area by $L$, the rough connection, curvature and profile motion by $C$, and the change from freezing the metric by $S_M$.

$$L=29y(1.25\,10^{-6})+16t(5.8\,10^{-8}),\qquad S_M=910y(.94\,10^{-6}).$$

$$C=29y(2.8h+3.25\sum_b w_b g_b)+80t(.00305)G+3t(3.2k_h+6.75\sum_b w_b b g_b).$$

Here $h=5.5\,10^{-8}$ and $k_h=1.61\,10^{-10}$ allow for rms first and second derivatives of the source field at the wall. The smooth terms allow for spin and flux transport and the wall magnetic field. Length, magnetic area and curvature insertions scale as $y,t,t$, respectively. The numerical weights allow for polarizations and Gaussian moments. For instance 910 allows about $5y$ of travel times a principal kinetic insertion of order 182. The $6.75=2.75+4$ allows both the connection derivative and the curvature endomorphism. The gradient and curl estimates are the same ones used for the one-loop wall in interaction note 2.


**One variation.** Write $d_i$ for the rms change of propagation due to a metric or connection variation, $p_i$ for its peak estimate and $x_i$ for a differentiated interaction. Per arc use

$$d_u=202m_b+13.5y g_b,\qquad d_A=c(32y a_b+4\,10^{-7}t),$$

$$x_u=(3.25\cdot29y+20.25tb)g_b,\qquad x_A=32tc(2.45G),\qquad s_u=1365y g_b,\quad s_A=0.$$

Use $m_b=(.023,4\,10^{-6})$ and $a_b=(.0165,10^{-6})$ for strain and gauge amplitude. The small short-wave rms estimates use the .12 momentum gap. For instance $G/.12\simeq4.3\,10^{-7}$ before polarization factors. Long waves have much smaller gaps. For the peak use $.055(202+9by)$ in bulk and $c(.054\cdot32y+.00035t)$ on the wall. For short waves replace .055 and .054 by .16 and .10, with .24 for bulk in the broader test. The coefficient 202 allows for principal kinetic variations including volume on a winding. The 2.45 bounds the curl in gradient units. The term $s_u$ differentiates the frozen metric comparison. Use $a_2=1.6\cdot16tc(7\,10^{-6})$ for the quadratic commutator in the gauge curvature. These are amplitude and moment estimates in the chosen norms.

With these symbols now **summed over arcs**, periodic YY has weights

$$V=C+L^2+LC+L S_M,\qquad J_i=x_i+L s_i+V d_i.$$

The force need not inherit the small residual $V$. A variation of an already small field-strength insertion can cost $x_i$ by itself. The coefficient for two identical probes is estimated by

$$C_{ii}=x_i d_i+\tfrac12(x_i^2+C p_i d_i+L d_i^2)+a_2\,\mathbf{1}_{i\ {\rm wall}}.$$

The first term differentiates an interaction and the propagation. The next three allow two differentiated interactions, a rough remainder with one probe at its peak and a smooth remainder with two rms probes. A rough background factor already uses one rms estimate, leaving room for only one more under Cauchy–Schwarz. The quadratic contact survives even at zero background. These are estimates of different insertions in the differentiated action. Differentiating a numerical bound on $V$ would not give a bound on its derivatives.

**Two different probes.** For the numerical reconstruction symmetrize each quadratic product. For example replace $x_i d_i$ by $(x_i d_j+x_j d_i)/2$ and $p_i d_i$ by $(p_i d_j+p_j d_i)/2$. Keep $a_2$ for two wall probes. This prescription specifies the mixed power estimate, including both orders of long–short bulk–wall mixing. It is a choice of how to implement the cross-term counting, not an inference from the diagonal Hessian entries alone.

**Check by hand.** For periodic YY with times $(200,500,1100)$ one gets $V=.00065983$, long $J=(.010715,.010974)$ and long $C=(.52996,.59317,.50522)$. These are dimensionless weights at a single integration point. Multiplying by the scalar measure and the unit conversions, then integrating, gives the first row below.


**Mixed and bulk loops.** For even BW, supersymmetry cancels the common flat contribution including the required contacts. Keep first-order departures. Use $V=C+L+(1.40/.94)S_M+8(6.65\,10^{-8})t_b+29(2.8)(2.65\,10^{-7})\sqrt{t_b}$, with $t_b$ the bulk arc time. In the formulas above change $x_i$ to $x_i+s_i$, omit $L s_i$ in $J_i$ and replace $C p_i d_i+L d_i^2$ by $V p_i d_i$. With a thermal shift or rotation allow the uncancelled value weight 1, slope $x_i+d_i$ and half the product of slopes plus the quadratic contact. With a rotation use the lesser of focused rms and peak orbital amplitude, and the single-insertion transport estimates in `marks`.

On BB allow the full scalar value. A bulk probe per arc costs

$$m_b'(180+12b\sqrt t)+(260\sqrt t+8bt)g_b,\qquad m_b'=(.022,4\,10^{-6}).$$

Use the sum as slope weight, half the product of sums as quadratic weight. A rotation can focus the waves as above. There is no direct wall gauge insertion in this count. A dependence on the wall field needs a boundary interaction or the change of the bulk three-form induced by the wall.

## 3. Separated contributions from the quadrature

| Evaluation | ppm | Long slopes | Short slopes | Long stiffness costs |
| --- | ---: | --- | --- | --- |
| Periodic YY in the script | 4.96 | .0785, .1284 | .0360, .0210 | .00338, .00865, .00457 |
| YY + BW in the script | 15.21 | .233, .230 | .0613, .0260 | .00553, .01032, .00627 |
| YY + BW in the argument | ≈15 | .23, .23 | .062, .027 | .006, .010, .006 |
| Broader YY + BW in the script | 21.56 | .329, .396 | .0865, .0367 | .00809, .01998, .00955 |
| Broader YY + BW in the argument | ≈21 | .32, .38 | .084, .037 | .008, .019, .009 |
| BB in the script | 14.46 | .193 bulk | .000330 bulk | .00131 bulk |
| Broader BB in the script | 20.61 | .274 bulk | .000464 bulk | .00185 bulk |

**Mixed bands.** In order BH, AR, BR, AH the combined YY + BW calculation gives $(.00431,.00359,.00214,.00437)$, rising to $(.01057,.00643,.00365,.01120)$. These reproduce the scale of the estimated .002–.005 and .004–.011 ranges. For BB the mixed bulk coefficient is about $.000008$ rising to $.000012$. In the argument the corresponding BB estimates are 14.4 to 20.5 ppm, .19 to .27 long force, .00038 to .00053 short force and order $.00001$ mixed stiffness.


**Two short waves.** The separated YY + BW bulk cost runs from .00288 to .01596, close to the original .003 to .015. The two-short costs help size the short response in the EFT guide. They are kept separate from the long and mixed costs in the final row.

**Implementation choices.** Logarithmic Gauss–Legendre quadrature uses $30<T_1<T_2$, with $u$ the square of a third quadrature variable. Below 30 the nonzero shortest distances are exponentially suppressed. For YY and BW stop at $2.4\,10^6$. Change the Gaussian width $e$ from 1.11 to 1.15, raise the short peak and multiply the whole wall weight by 1.5 when the longest actual arc time reaches $10^4$, by 7 instead from $3\,10^5$. For BB widen the Gaussian and increase the upper limit from $5\,10^5$ to $1.5\,10^6$. The script repeats the test at 32 and 48 nodes in each log-time direction. Differences between quadrature conventions are separate from the physical uncertainty of the power estimates. Section 6 propagates the larger numbers.

## 4. Coincident vertices on the wall

**Soft momentum.** A pair of massless wall propagators gives a Feynman parameter integral with moment $\int_0^1 x^3(1-x)^3dx/6=1/840$. Subtract the analytic local pieces. The surviving logarithm relative to the kinetic term has coefficient $b_Y=30\lambda_b^2/[(4\pi)^5\,840]=.088$ multiplying $(p^2)^3\log p^2$. Transforming this power to proper time gives $6b_Y/t^3$. Multiply the one-loop wall density from `wall_recipe.py` by that factor and apply the one-arc weights of section 2. In `collapse` the periodic estimate falls from 15.90 ppm before cancellation to .00206. Even allowing a tensor factor of 200 gives about .41 ppm.

Mixed wall–bulk returns have ninth-power suppression. The two relative weights used for a wall and a bulk pole, or two wall poles attached to a bulk line, respectively, are

$$\frac{5.35\,t^{-9/2}}{|\Gamma(-9/2)|},\qquad
\frac{256}{2480}\frac{45(\log t+|\psi(-9/2)|)t^{-9/2}}{|\Gamma(-9/2)|}.$$

Here $\psi$ is the logarithmic derivative of $\Gamma$. The 5.35 estimates $\kappa^2 256/[(4\pi)^{11/2}\Gamma(11/2)]$. The factor 45 allows for tensor and log uncertainty on the wall bubble. The code gives .412 and 2.640 ppm, long bulk slopes .00191 and .01226, and stiffness costs .0000044 and .0000285. This explains why soft contacts alone use only part of the 9 ppm and very little of the short-wave force.


**Hard tangential transfer.** Let $K$ be the largest momentum transferred by the perturbation. For this test allow the gradient of a probe at $K$ but the undifferentiated amplitude at $K/2$. This allows a range of momenta. Use

$$U=12\sqrt{N_z}s_0\left[\frac{230+9K\sqrt t}{K/2}+34(3.25)\sqrt t+7tK\right],$$

$$A=2.5c G\left[\frac{35\sqrt t}{K/2}+12t\right].$$

Integrate these weights against the one-loop winding density times $12K^6$ for YY or $15K^9$ for BW. These coefficients include angular, spin and logarithmic uncertainties. For example 12 is about 136 times .088. On a translation a single hard probe requires momentum from the background. Integrating by parts in its oscillating phase costs a derivative on the background divided by $K$. Use $[(230+9K\sqrt t)1.6\,10^{-7}+10\sqrt t(3.6\,10^{-8})]/K$. A rotation can absorb one transfer. For YY allow $r\exp[-t(K/6)^2]$ from focus and the Gaussian at the displaced momentum, for BW allow $r$ without damping. Include bulk heights for BW.

Two hard probes can balance. Use $U^2,A^2,UA$ without the background-gradient saving, with $r^2$ for rotations, even dropping the usual factor $1/2$. At $K=.36$ the reconstruction gives

| Return | Bulk slope | Wall slope | Bulk cost | Wall cost | Mixed cost |
| --- | ---: | ---: | ---: | ---: | ---: |
| YY | .0681 | .0174 | .00247 | .000191 | .000676 |
| BW | .0858 | .0227 | .000497 | .000035 | .000129 |

The examples in the argument are about (.075, .019) and (.085, .023) for the slopes. The summed two-probe matrix acting on $(7,.85)$, multiplied by 2, gives an additional $(.0429,.0117)$ in force units as the short fields move. At $K=.12$ the two-hard bulk costs are only about $.00000144$ and $.000000012$. In a mixed band, one hard plus one long orbital insertion instead gives about .00087 and .00111 on bulk at .36. This is one of the contributions beyond the separated long–short costs.

**Normal transfer.** Momentum normal to the wall is unconstrained at a boundary vertex. For a soft wall wave, subtracting local powers from $\int dq\,2q^{10}/(4q^2+m^2)$ leaves a magnitude $(\pi/4)(|m|/2)^9$. The factor $2\kappa^2 256/[(4\pi)^5\Gamma(5)]$ gives about .13 multiplying the ninth power. Allow 1.6 in the normal channel and test 5.35 separately. Multiply $|m|^9$ by $(100/|m|+20\sqrt t)8 s_0\sqrt{N_z}$ against the wall winding density. At $|m|=.36$ the bulk slope is .111 at 1.6 and .371 at 5.35. Multiplying .371 by one long orbital weight $.023(202+9(.12)\sqrt{600})/1000$ gives a mixed cost of .00195. The .371 is a stress case for an alternative coefficient. It is not another contribution to add to .111.


**Where the extra boundary factor belongs.** A boundary-to-boundary propagator on a hard bulk arc scales as $1/K$, whereas integrating into the bulk gives $1/K^2$. Relative to the ordinary count a shortened bulk arc can cost $K\sqrt{t_1}$. Apply it in `bshort` on the shortest bulk arc, even dropping the third-distance suppression and the periodic cancellation. The bulk force is about .0091 on translations and .00067 on rotations. The corresponding mixed bulk costs are about .00014 and .00003. Allow .02 in force and .002 in cost.

A related projection occurs when a hard wall bubble attaches to a soft bulk propagator. The explicit transverse traceless metric example has coefficient $\kappa^2 248/[2(4\pi)^5\,840]=.572$ on $p^{10}\log p^2$. For scale, apply the extra $K\sqrt t$ with weight $(256/2480)(.572)|\log K^2|$ in place of 15, using a Planck subtraction scale. It costs about $(.0074,.0021)$ in slopes. The same insertion with two hard probes costs $(.000044,.0000043,.000013)$ and with one hard and one long bulk probe about $.00010$. Each entry is below 13% of the corresponding unprojected estimate with coefficient 15. This comparison illustrates how the larger aggregate coefficient accommodates an enhanced propagator in a channel with a smaller coefficient.

**What decides the assignment?** In the [boundary propagator calculation](Boundary.md), the two cuts of the mixed diagram have different surviving lines. A mixed wall–bulk bubble already includes the boundary power. A wall bubble with a soft bulk return can pick up the extra factor. The resulting short-wave tests fit the joint estimates. Multiplying *everything* by the factor gives (.922,.267), an example of double counting. Only the detailed off-shell tensor coefficients require power counting here.

**From tests to the allocated forces.** Adding the two hard tangent estimates, the two-hard response on the displacement box, the .111 normal term and the .02 allowance for a shortest bulk arc gives $(.328,.052)$. Including the projected metric example and its two-hard response for scale gives $(.336,.054)$. Compare with the joint short-force allocation $(.40,.074)$ for shrinking diagrams. This subtotal illustrates the size and leaves room for further terms. The tests have overlapping domains. The contact allocation also allows 9 ppm and long slopes $(.15,.08)$. For scale, acting on 9 ppm with the three long orbital weights of section 2 at the example times gives slopes of order $.13$ in bulk and $.11$ if all three arcs were charged wall arcs. A BW graph typically has fewer gauge insertions. The $0.08$ wall allocation is a joint power estimate, not an inequality obtained by assigning three wall arcs to every graph.


## 5. Coincident and reflected bulk paths

A contraction against a single wall reflection conserves only ten components of momentum. After shifting the tangent loop momentum by $x p_T$, its denominator depends on $X=x(1-x)p^2+x^2p_z^2$. The ten-dimensional two-pole integral with $j$ contracted tangent momentum pairs gives, after local subtraction, $X^{3+j}\log X$ with coefficients of magnitude $(1/6,5/24,30/120)_j/(4\pi)^5$. The remaining numerator and pole give $p_z^{2i}(p^2)^{1-i-j}$, with $i+j\le2$. Multiply the six terms in order of increasing $j$, then increasing $i$, by the tensor allowances $.35(4,24,19,14.4,20.4,1)$. These come from estimating the quartic numerator on unit momenta, shifting the loop momentum and interpolating its normal and tangent powers. Include the bulk normalization of section 1 and density $2/Z$.

**Numerical recipe.** In `reflected` test the finite-part uncertainty with $\log X-4$. Split the log into $\log(xp^2)$ and $\int_0^x [1-p^2/(p^2-y p_T^2)]dy/y$. At nonzero tangent separation $R$ the elementary power transform is

$$\int\frac{d^{11}p}{(2\pi)^{11}}e^{ip\cdot R}(p^2)^s=\frac{4^s\Gamma(11/2+s)}{\pi^{11/2}\Gamma(-s)} R^{-11-2s}.$$

Differentiate in $s$ for the log, or in the normal separation for factors of $p_z$. For the angular part divide by $(1-y)p^2+yp_z^2$. Polynomial terms without a propagator are local. In the remaining numerator put $p^2=-yp_z^2/(1-y)$ and rescale the ten tangent momenta. The code integrates the absolute coefficient in $x$. For a pure vertical return use the dimensionally continued tangent integrals with $n=10-2\delta$. Their dimensionless factors are $\Gamma(3-n){\rm B}(2-n/2,2-n/2)/(n/2-1)$ and $\Gamma(1-n/2)^2$. Multiply by $(4\pi)^{-n}$ and the one-dimensional transform of $|p_z|^{18-4\delta}$. Average at opposite small $\delta$ to remove the simple pole. These computations test scales of finite terms after subtraction.

**From images to energy.** At tangent length 115, the estimate is .739 ppm per sign and reflected pair. There are two signs and three pairs. The quartic diagram costs .0901 per sign per unit tensor coefficient, with 9 allowed. The vertical pair at height 187 costs $.35(16\cdot.01074+40\cdot.01875)$ per sign and pair. The three subtotals are 4.43, 1.62 and 1.94 ppm. A 2% shortening with nineteenth-power decay raises the sum to 11.73 ppm. Allow up to 13 including the other returns. Longer displacements and rotations have distance or area suppression.


**From energy to derivatives here.** In this soft part the probes act on a propagating kernel with known length and momentum powers. Take three bulk insertions of the size in section 2 at $t=900$, typical of the 600–1200 range. Their sum is 14.735. At 13 ppm one gets $13(14.735)/1000=.192$ in force and $13(14.735)^2/(2\cdot10^6)=.00141$ in cost. This motivates the estimates .20 and .002. A hard insertion in the bubble itself needs a different test.

**Hard part.** Multiply the bulk determinant density by the following one-probe weights for a reflected and an identity bubble, respectively,

$$\frac{8t}{187}\frac{\kappa^2 256}{2(4\pi)^5\Gamma(5)}K^{10}\frac{2g_b}{K},
\qquad t\frac{\kappa^2 256}{(4\pi)^{11/2}\Gamma(11/2)}K^{11}\frac{2g_b}{K}.$$

The factor $t$ inserts the self-energy into the propagator. The factor $2g_b/K$ converts the gradient into strain with a factor two of momentum latitude. The reflected pair has a ten-dimensional momentum integral, the identity pair eleven. At .36 the slopes in `btransfer` are .00337 and .0124. Adding a second long insertion gives costs $.000019,.000067$. Compare with the estimates $.0034,.014$ and about $.0001$ combined. Allow order .16 for the hard short force, about ten times these estimates, for logs, angular factors, changes of the background and other hard contractions. For instance a change of Feynman moment from $1/24$ to $1/6$ costs a factor four. The force allows even hard momentum on every numerator power. This is an uncertainty estimate.

## 6. What determines the final 69 ppm row?

**The forces.** Start from the separated and contact scales above. The difference between the rounded allocations and the total is included to show the uncertainty assigned to each channel.

| Diagrams with wall lines | ppm | Long bulk, wall | Short bulk, wall |
| --- | ---: | --- | --- |
| Separated allocation | 21 | .38, .35 | .13, .06 |
| Shrinking allocation | 9 | .15, .08 | .40, .074 |
| Allowance beyond the two allocations | 5 | .09, .04 | .06, .016 |
| With wall lines | 35 | .62, .47 | .59, .15 |

The separated cases and the allocations are joint estimates. For instance .38 in the broader long **wall** example uses .03 above the .35 allocation. The reconstructed .396 exceeds even the .35 plus .04. The sensitivity check below keeps the remaining allowance intact.

Bulk alone gives $21+13=34$ ppm. The broad separated slope .27 and reflected .20 leave .06 within the adopted .53 for changes on the displaced fields and later orders. In short bulk the separated slope is only about .0005. Allowing .16 for hard transfer leaves about .0195 within .18. For a gauge variation the direct bulk calculation gives zero. Keep small additional wall-force allowances of .021 and .013 for effects involving boundary coupling or flux extension. Classical note 3 gives a linear extension coefficient below .00354 in its gradient units, and a quadratic coefficient .174. There is no universal multiplication of a bulk force by .00354 that reproduces either wall entry.


**The stiffnesses.** For the broad separated integrations, the long costs with wall lines are about $(.008,.020,.010)$. The hard tangent two-probe example at $K=.12$ costs only order $10^{-6}$. Nine ppm times two typical long orbital weights of order 14 cost about $.0009$. Allow additionally for differentiated transport, contacts and changes along the displacement. The three long costs adopted with wall lines are $(.018,.026,.019)$. Relative to the broad separated values, these leave about $(.010,.006,.009)$.

Across bands, the reconstructed wall-line costs in section 3, taking the larger of the two mixed orders, are about $(.0106,.0064,.0112)$. The adopted $(.021,.016,.019)$ leave about $(.0104,.0096,.0078)$. For scale, the one-hard plus long tangent tests cost about $.002$ combined on bulk, the normal projection about $.002$ in the high-coefficient test and the shortest arc up to $.002$ in the allocation. Even all three fit inside the bulk difference. The comparison reserves room also for lift, contact, repeated propagation and less favorable mixed polarizations.

For BB the two leading long bulk costs, $.00185+.002$, fit inside $.008$. The mixed-band bulk estimates from sections 3 and 5 are order $.0001$ against $.005$. The wall and mixed terms require at least one gauge-sensitive vertex or flux extension. For example a second derivative acting on the lift can produce a wall cost linear in a small bulk force even if two first-order lift factors would be tiny. The adopted wall and mixed allowances are (.002,.003) for long waves and (.001,.002) across bands. Like the small wall slopes these are joint power-counting allowances. The argument gives no unique independent integral for each residual allowance.

**Later orders.** A typical additional wall loop costs $(p/.50)^6$, about $.000064$ at .10 but $.139$ at .36. This explains why the uncertainties on hard probes matter most. As a check, insert $6!/(.50^2 t)^6$ for a twelfth-power shrinking term in the wall translation density even before cancellation. The script gives about 2.7 ppm at width 1.15, of the order of the originally estimated 2.5. Such estimates motivate retaining room for further loops. They do not bound every order of an asymptotic series.

| Final joint estimate | ppm | Long slopes | Short slopes | Long costs | Long–short costs |
| --- | ---: | --- | --- | --- | --- |
| Wall lines | 35 | .62, .47 | .59, .15 | .018, .026, .019 | .021, .016, .019 |
| Bulk only | 34 | .53, .021 | .18, .013 | .008, .002, .003 | .005, .001, .002 |
| Combined before rounding | 69 | 1.15, .491 | .77, .163 | .026, .028, .022 | .026, .017, .021 |

**Sensitivity to the reconstruction.** Raise the nominal row wherever the broad separated estimates exceed the examples used in the comparison. Use the excess above .35 for the wall force. Retain .491 and .163 for the initial combined wall slopes. Round the additional energy up to a whole ppm, forces to .01 and costs to .001. This adds 1 ppm, long slopes (.01,.05), long costs (.001,.001,.001) and mixed-band costs (0,0,.001). With all other inputs unchanged the original long coefficient is .47045, the joint comparison retains at least .030 with the separate packet and additional-sector estimates held fixed, the largest displacement fraction .899 and the total 280 ppm. The nominal 279 ppm and the 405 ppm well tolerance are unchanged. This particular test varies the separated contributions only.

