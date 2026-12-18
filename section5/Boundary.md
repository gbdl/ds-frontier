# When does a bulk propagator give an extra power of momentum?

**Result.** The placement follows from the normal coordinates of the vertices. A hard bulk line beginning and ending on the wall has a different power from one integrated into the bulk. A soft bulk return attached to a hard wall bubble also needs its boundary measure. Both cases were included in the original power counting. With the ordinary-coupling estimates, the tested short forces and stiffnesses fit the allowances. The propagator fixes the power exactly in the local flat limit. The size of the combined response to different off-shell fields is an EFT estimate.

Run `python check_boundary.py`. Read [the 69 ppm calculation](Higher.md) for the normalization, probe weights and image sums. Here $p$ is the magnitude of Euclidean momentum parallel to the wall, $m$ the momentum normal to it, $K$ the magnitude of a hard transfer and $t$ a proper time. None of these symbols denotes the warp profile in this note.

## 1. Read the endpoints from the action

Use the leading Hořava–Witten couplings (Hořava and Witten, hep-th/9603142, §4, and Moss, hep-th/0403106, on boundary conditions). Varying the wall action with respect to the induced metric gives $\frac12\int_{\partial}\sqrt h\,T^{ab}\delta h_{ab}$ up to the overall action sign. With canonically normalized fields the vertex has the structure

$$\kappa h^{ab}_{\rm can}\,{\rm tr}\left(F_{ac}F_b{}^c-\tfrac14 h_{ab}F^2\right).$$

Expanding in two gauge waves gives a vertex localized at $z=0$ with one tangent derivative on each wave. The fermion stress tensor and the coupling of the tangential gravitino to the supercurrent are localized there too. Their numerators carry momenta. The gauge Chern–Simons condition prescribes the tangential three-form on the wall. Its variation couples to the conjugate normal flux. The gaugino also couples to $H_{abc}=G_{nabc}$. A flux insertion must retain its derivatives. Include the quadratic variations of the same wall action and boundary condition.

Let $I$ restrict a bulk field to the wall. Two induced-metric vertices contract through $I G I^*$, with $G$ the bulk Green function. A bulk kinetic variation between them inserts $-I G(\delta P) G I^*$, where $P=G^{-1}$ and the insertion is integrated over the interior. Two variations give

$$I\big[G(\delta_1 P)G(\delta_2 P)G+G(\delta_2 P)G(\delta_1 P)G-G(\delta_{12}P)G\big]I^* .$$

Differentiate the boundary vertices as well. A variation localized on the surface introduces another restriction. A bulk insertion involves integration over its normal position. A normal-flux endpoint differentiates the kernel. These operations determine the momentum powers also when the two incident waves have opposite momenta. The number of variations by itself gives no multiplicity of boundary enhancements.

## 2. Do the normal integral

On the half-space the inverse of $p^2-\partial_z^2$ for an even or odd component is

$$G_\pm(p;z,z')=\frac{e^{-p|z-z'|}\pm e^{-p(z+z')}}{2p}.$$

The two images solve the reflecting or vanishing boundary condition. In the physical, gauge-fixed channels tensor projectors are dimensionless. For first-order fermion propagation act on the scalar kernel with the Dirac numerator and the boundary projector. The scalar denominators give

| Endpoints | Kernel after normal integration | Momentum count |
| --- | --- | --- |
| Wall gauge field | $1/p^2$ | Ordinary ten-dimensional pole |
| Even bulk field, two wall values | $G_+(p;0,0)=1/p$ | One power of $p$ more than a ten-dimensional pole |
| Even bulk field, one wall and a bulk wave | $\int_0^\infty dz\,G_+(p;0,z)\cos(mz)=1/(p^2+m^2)$ | Ordinary bulk pole |
| Odd bulk field, two wall values | $0$ | No such exchange |
| Odd field, two normal derivatives | $\partial_z\partial_{z'}G_-(p;0,0)=-p$ after local subtraction | No inverse soft pole |


For the last line, subtract the local constant in $(2/\pi)\int_0^\infty dl\,l^2/(p^2+l^2)$. For a prescribed boundary value the Dirichlet-to-Neumann operator has magnitude $p$. In $H$, the tangent derivative of an even component likewise brings its own momentum. No undifferentiated odd pole is available. A bulk vertex connecting two even segments at tangent magnitudes $p,p'$ gives the normal integral $(p+p')/[pp'((p+p')^2+m^2)]$ before numerator factors. For $p=p'$ this is the origin of the normal-transfer integral in section 4 of the worked calculation. A hard normal transfer does not replace the tangent $p$ in the wall propagator by $|m|$.

On the compact cover sum the same Green functions over images. A return at height $d$ has the extra $e^{-p|d|}$ in momentum space. Equivalently,

$$\frac{e^{-p|d|}}p=\int_0^\infty dt\,\frac{e^{-p^2t-d^2/(4t)}}{\sqrt{\pi t}}.$$

For a single surface inverse insertion on a return, converting this $dt/\sqrt{\pi t}$ to the determinant measure $dt/t$ gives the relative weight $\sqrt{t/\pi}$. Thus allowing $K\sqrt t$ on top of $K^9$ covers the heat weight of a $K^{10}$ insertion. For ordinary separated propagation this normal density is already in the three-line integral. The constant $1/\sqrt\pi$ and the factor of two from reflection are included in that density. In comparing powers below use $p_{\rm soft}\sim1/\sqrt t$. The positive weight $K\sqrt t$ is a power estimate. It is not a pointwise identity for Fourier transforms with nonzero winding.

## 3. Cut the mixed diagram in the two possible ways

**(i) The surviving line is a wall line.** Shrink a wall and a bulk propagator. With their tangent loop momentum $l$ the denominators scale as $1/l^2$ and $1/|l|$. Two stress vertices cost four momenta. In ten dimensions the inverse wall interaction scales as $\kappa^2 K^{10-2-1+4}=\kappa^2 K^{11}$. Relative to a wall kinetic term this costs $\kappa^2 K^9$. At soft incoming wall momentum the field strengths or the covariant kinetic operator supply the exterior derivatives. Insertions on them are among the one- and two-variation weights. The boundary power of the bulk line has already been used. For pure wall diagrams there is no bulk propagator.

There is also a separated configuration in which the **whole shortest bulk segment** is hard. Its occupation integral at zero height is $1/K$ instead of the soft normal density times $1/K^2$. Relative to using the normal density at the longer time $t_1$ the extra power is $K\sqrt{t_1}$. Apply it once in `bshort`. The integral already includes a normal density on the shortest arc, so this test overestimates the enhancement by using the longer time as well. A hard segment ending at a smooth integrated bulk vertex has the extra integration length of order $1/K$. A surface delta function removes that integration. The resolvent in section 1 distinguishes these cases.

**(ii) The surviving line is a bulk line.** Shrink the two wall propagators. Now both denominators scale as $1/l^2$. After local subtraction the inverse surface interaction on the bulk field has scale $\kappa^2 K^{10-2-2+4}\log K^2$. Contract it with $G_+(p;0,0)$ to form the trace. With no transfer, $p=K$ and the relative power is $K^9$. If a variation supplies hard momentum inside the bubble while the bulk return stays soft, the power can be

$$\frac{K^{10}}{p_{\rm soft}}=K^9\frac K{p_{\rm soft}}\sim K^9 K\sqrt t.$$

This assignment is fixed by the graph. Two opposite kicks can keep the return soft. Charge the factor once for that propagator also with two kicks. If the return itself is hard there is no ratio of hard to soft momenta. Two return lines after a surface insertion must each use their actual momentum. Analytic local terms are matched once, and repeated short-wave propagation is included in the response estimate. Variations of a quartic contact with a bulk return obey the same endpoint rule.

The alternative of multiplying every mixed term by $K\sqrt t$ counts the boundary power twice in case (i) and also assigns a soft pole to hard returns. The large numbers from that operation are not estimates of an additional physical graph.


## 4. How big is the surface interaction?

One explicit normalization comes from the wall stress two-point function. In the locally flat supersymmetric reference problem the vector, ghosts and chiral spinor in the squared operators have weights $1,-2,-1/2$. Their common principal variations have zero net multiplicity, $10-2-16/2=0$. The two spin-connection traces also cancel (equal vector and weighted spinor rotation indices). For a transverse traceless (TT) metric wave the linear scalar curvature is zero. The vector Laplace operator has a remaining Ricci endomorphism $\delta R_{ab}=p^2 h_{ab}/2$. The spinor scalar end vanishes. The nonanalytic TT piece is the contraction of two Ricci ends. In $\frac12{\rm Tr}\log P$ the coefficient of the pair is $-1/4$. Put $h=2\kappa h_{\rm can}$ and double the quadratic coefficient to read the inverse propagator. The two massless denominators give

$$\frac{(p^2)^3\log(p^2/\mu^2)}{(4\pi)^5}\int_0^1 \frac{[x(1-x)]^3}{3!}\,dx,\qquad
b_{\rm TT}=\frac{248\,\kappa^2}{2(4\pi)^5\,840}=0.57214.$$

The sign in the inverse from the pair is negative. Use its magnitude. Contact and analytic terms depend on the subtraction prescription. This logarithmic coefficient is a calculation in the reference channel.

**Why use this scale?** At timelike tangent momentum, the normally propagating bulk states form a single massive multiplet of the sixteen local supercharges. The on-shell absorptive quadratic form obtained by summing the intermediate states of a complete wall multiplet commutes with those charges. On canonically normalized states its invariant part is scalar. This motivates a common scale for the flat physical response. The nonuniform off-shell third and fourth functional derivatives also vary the tensor projectors, connections, flux, metric factors and gauge lift. The on-shell argument does not equate all these derivatives to the TT coefficient.

In the winding measure for the wall used here, replace the gauge trace weight $2480$ by the bulk weight $256$ for the remaining bulk line. The factor $248$ in $b_{\rm TT}$ counts the internal gauge loop and stays in place. Use $\mu=1$ in Planck units for the logarithm. For the test give every bulk state the TT scale and retain the full bulk and wall probe weights, including the two-probe contacts and propagation as estimated in the worked calculation. In particular, the wall column below is a power estimate using gauge insertions. A gauge slope does not follow by differentiating the flat TT coefficient alone. On a color-singlet unwrapped loop a single isolated generator has zero trace. A background insertion or other coupling can remove this saving.

Thus the new test uses $(256/2480)b_{\rm TT}|\log K^2|K^9 K\sqrt t$ for the hard wall bubble with a soft bulk return. Keep the full $15K^9$ comparison on the other mixed powers. The original tangential mixed slopes, .085 and .023, are joint estimates. Charging the projected example separately on top of the full $15K^9$ test can overlap with that estimate. We do so here to see whether the small subtotal matters. The weight 45 used for a soft wall bubble in the worked calculation tests a different momentum integral. It is not a computed hard vertex.

## 5. Compare the forces and stiffnesses

Use the broader width 1.15 and $K=.36$. Write $f$ for a multiplier of the entire projected example. The reference calculation uses $f=1$. The test with $f=8$ is an additional sensitivity check, chosen close to the force limit. It is neither a new matching condition nor a derived upper bound on the multiplier.

The unprojected mixed tangent test gives slopes $(.08579,.02274)$. The separately charged projection gives $(.00742,.00215)$, plus $(.00064,.00019)$ from its two-short quadratic matrix acting twice on the displacement $(7,.85)$. Together with the pure wall tangent test, the normal force .111 and the shortest-arc allowance .02, the hard force estimate becomes

$$(.32763,.05180)+f(.00806,.00234).$$

For the long–short test multiply each tangent one-hard weight by the long peak orbital weight for either field, retaining both orders. For the normal channel use the same long weights inside the integral with coefficient 1.6. This costs .00142 in long bulk–short bulk and .00186 in long wall–short bulk. In the shortest bulk test allow .002 for the long bulk insertion and integrate the long wall weight over the two wall arcs (.000283). Add the broader separated costs. For two short waves add the separated and the two-hard tangent costs. The latter includes the full quadratic products without the usual half. The two-short subtotal leaves the remaining normal, contact and repeated-response costs to the original joint estimate.

| Quantity in the wall-line sector | Reference test | Eightfold test | Original allowance |
| --- | --- | --- | --- |
| Short forces from hard subgraphs, bulk / wall | .336 / .0541 | .392 / .0705 | .40 / .074 |
| Long–short costs, bulk / wall / larger mixed order | .0161 / .00725 / .0162 | .0168 / .00773 / .0175 | .021 / .016 / .019 |
| Two-short costs, bulk / wall / mixed | .0190 / .00264 / .00480 | .0193 / .00267 / .00490 | .042 / .026 / .024 |

For the interval $.12\le K\le.36$ the script partitions the band into 60 intervals. Use the lower endpoint in the decreasing rotational Gaussian and the upper endpoint in the increasing powers, including the powers times the absolute log. The separated, shortest and normal contributions to the stiffness are kept at their upper-band tests. The resulting eightfold force estimates are below $(.394,.071)$. Both stiffness comparisons still pass. This tests the integrands and numerical quadrature in the stated band.

**Another check with two short waves.** A second orbital insertion on the normal term, using the broadened short peak weights of section 2 of the worked calculation, gives a bulk cost .00777 and mixed cost .00344. Even adding these to the eightfold two-short subtotal gives less than (.0271,.0027,.0084). This exercise prices a variation on the returning line. Further variations inside the local vertex have their own tensor coefficients. The normal force above is estimated directly on the moving profiles. These separate stiffness comparisons assess propagation and are not additional forces in that estimate.

**Assessment.** The endpoint rule and these sizes support the original EFT estimate. At .36 the two force allocations would be exhausted at $f=8.98,9.50$ holding the other tested terms fixed. Additional effects also use that room. All slopes and costs in the table are positive estimates of adverse magnitudes. The exact statement about the boundary pole and the calculated TT logarithm do not set a universal ceiling on all off-shell vertices. Ordinary combined couplings and short-wave response remain the physical hypotheses. In the short-force row with wall lines, the separated allowance (.13,.06), the hard allowance (.40,.074) and the further allowance (.06,.016) give (.59,.15). The broader separated calculation gives (.087,.037). The pure bulk terms are unchanged. The combined estimates and the 279 ppm comparison therefore remain as in the original argument.

