# The displayed flux tuple is available

For the wall with $j=1$ and the product negative OM5 links, there is a simultaneous choice
$$ (p_1,p_2,p'_1,p'_2,g)=(4,4,-4,-4,79968),\qquad c_0=-8,\qquad p'_3=20/3.$$
Here $j=1$ means that the magnetic transition along $v$ is $c={\rm diag}(-1,-1,1)$. Periods are labeled at zero continuous wall amplitudes and with the flat frame connection. The [range argument](Sector.md) only needs existence somewhere in its range. This additional calculation constructs the displayed point. The gluing and periods are discrete mathematics. No estimate of an interaction strength enters. Section 6 shows why the other pair in the range proof is excluded at these same data.

| Operation | Four mixed coefficients modulo 8 | $g$ modulo 8 | $p'_3$ modulo 8 |
| --- | --- | --- | --- |
| Shift and product links, gauge character temporarily zero | $(0,0,0,0)$ | 0 | 0 |
| Add the actual wall gauge character | $(0,0,0,0)$ | 4 | $-4/3$ |
| Add the closed sweep | $(4,4,4,4)$ | 0 | $-4/3$ |

These are successive representatives. Independent integral steps of eight in each column finish the construction. In particular, one must include the change of $g$ produced when the sweep is closed.

## 1. What is being quantized?

Use the deck motions, wall transitions, shifted lift and integral bundle check in [sections 1–2 of the sector note](Sector.md). In products of forms write $x,y,u,v$ for the coordinate differentials, $w=ds$ and $f=dt+4x_{\rm coord}\,dy$. Each glide flips two of the three pairs $(x,u),(y,v),(f,w)$. Reflection of $z$ flips $dz$. The four-form has the required transformation with the orientation sign for **any** coefficient of the following triples times $dz$. The parity of $(p_2+p'_2)/4$ asks instead which integer periods can be realized with the boundary data held fixed.

| Coefficient | Triple in $G_4/q$ before $dz$ | Test form |
| --- | --- | --- |
| $p_1$ | $xvw$ | $yuf$ |
| $p_2$ | $yuw$ | $xvf$ |
| $p'_1$ | $xvf$ | $yuw$ |
| $p'_2$ | $yuf$ | $xvw$ |
| $g$ | $xyf$ | $uvw$ |
| $p'_3$ | $uvw$ | $xyf$ |

Pair with the test form over the quotient in the limit of shrinking excisions described in section 2. Each row gives its coefficient times $\pm 1/16$. The Poisson field with only transverse legs, the fixed $-8uvf\,dz$ and the adjustable exact $xyw\,dz$ pair to zero. The six tests span real third cohomology by the invariant coframe computation in the sector note. Thus they determine the real relative class of a difference with the same boundary and link data, by twisted Poincaré–Lefschetz duality. We construct **integral** changes first and read their real coefficients this way. We never infer integrality from these six real tests alone.

## 2. Fix a common origin for the six offsets

Use the shared quarter-arc Thom cochains of section 2 of the sector note. Temporarily take zero gauge character at the wall. This is subtraction of the wall gauge contribution, without removing any planes or changing the gravitational shift. We give the integral wall trivialization explicitly because mere vanishing of the characteristic class does not specify the periods.

In the transverse intersection description of cochains, denote the doubled twisted Thom current by $C$ and the untwisted spin Thom current by $\Lambda$. In the wall framing $b=(C+\Lambda)/2$ is integral, since the two cochains have the same mod-two representative. Each bulk arc carries the whole $t,s$ fibre at fixed $x,y,u,v$. All six tests vanish on it. We need a wall three-chain $H$ bounding the two-cycle dual to $b$, with the same six vanishing integrals.

1. At each cone the two odd–odd ends contribute two positive full fibres. The two mixed components contribute two negative full fibres, one end per component. Move these four fibres to $u=v=0$ at fixed cone along paths in the $u,v$ plane. Sweep the full parametrized torus throughout, so at the destination each covers the quotient torus twice. The signed ends cancel. Each sweep has at most one transverse tangent and all tests vanish.
2. The even–even ends occur in pairs of labels related by adding $(1/2,1/2)$. Choose the positive twisted end at $(0,0)$ and $(0,1/2)$, one per pair, at **both** cones. The half-sum contributes one positive quotient torus for each such label. Both labels are invariant under the glides on the wall.
3. For each label, project these two tori to the two positive exceptional circles in the $x,y,t$ three-manifold. Orient the $s$ fibre with sign line $E$ of the sector note. The circles represent $AB=d$ and $TXAB=T+d=3d$ in twisted first homology, where $2d=T$ and $2T=0$. Their sum bounds an integral two-chain with coefficients in $E$. Take the entire $s$ circle over that chain. Its orientation sign cancels $E$. This integral three-chain bounds the two quotient tori, each once. All tests with $du$ or $dv$ vanish, and $xyf$ pulls back from a two-chain. This last use of the **sum in the order-four group** is specific to twist four.

For clarity, here is how the bounding chain enters differential matching. Use currents as representatives, or intersect with transverse chains. Write $I$ for the signed dual of $H$ so $dI=b$. Write the flat frame character as $(\Lambda,h_\lambda,0)$ with $dh_\lambda=-\Lambda$. The spin character pulls from the base orbifold and the common Thom representative is already defined before adding $t,s$. Thus the change of representative can be made there too. More explicitly, on that orbifold with $u,v$ added the cone Thom class times the Euler class of the sign plane is unchanged by replacing the zero section by the sine section. The homotopy of sections gives the integral change of cochain there. Transport the real cochain of the flat character by the same change.

To see why this gives zero **real pairing** even with torsion in the spin class, now pull the transported cochains to the degree-four wall cover before the glides. There they come from $T^4_{xyuv}$. A real current primitive exists on that torus because the spin class has zero real image. Average over the glides. There is no invariant real degree-three ambiguity on the transverse torus. Invariance requires even counts from both $(dx,du)$ and $(dy,dv)$, impossible in degree three. Hence any invariant closed real difference there is exact. Pair the transverse primitive with each lifted test and divide the integral by four to return to the wall. Every product vanishes by degree since the test has only one of the two fibre legs. The division by four applies only to real integrals **after** the integral change of cochain and mod-two matching.

Put $G_4/q=C/2+dh_C$ in this representation. The wall value $h_C=-I-h_\lambda/2$ gives zero tangential curvature and trivializes the **integral** half-sum, since its real cochain after adding half the frame character is $-I$. Extend this correction through a collar. By Stokes its six pairings vanish. On the links use the product prescription, replacing the transverse point current on the link by the angular charge form of the same period. The primitive is transverse there and likewise contributes no pairing. Equivalently take the limit of shrinking excisions, with the paired product caps. Smoothing currents in the same relative class leaves the pairings unchanged. This gives the first row of the table with the mod-two identification retained. It does not choose a new half of a torsion class by dividing its real image by two.


**Finite excision and the volume normalization.** For the period representative in section 1, subtract the isolated transverse angular field from the Poisson plus homogeneous field locally on a covering tube. The remainder is smooth and closed there. Radial contraction to the two-torus gives a primitive, since a four-form restricts to zero on the torus. The contraction formula integrates the insertion of the radial displacement into the smooth form, so the primitive is $O(r)$ in a regular frame at distance $r$. Average with the required signs. Subtract the derivative of the primitive times a cutoff (that is, $d(\chi\,\mathrm{primitive})$) to give the product field at the finite link. The boundary integral of the primitive against a test tends to zero as the radius shrinks. The product charge and the absence of extra flat torus data are fixed throughout. There is no further real link ambiguity since $H^3(\mathbb{RP}^4\times T^2;\mathbb R_L)=0$, as seen from the antipodally odd cohomology on the sphere cover. This justifies using the full volume $1/16$ in the relative comparison.

## 3. Compute the six wall periods

At the reference connection the gauge degree-four character has zero curvature ($\mathrm{tr}\,F^2=0$) and zero **integral** characteristic class by the bundle calculation. Hence it has a lift to a closed real wall three-form $\alpha$, unique up to integral periods. Indeed the obstruction to lifting a flat class in $H^3(S_{\rm wall};\mathbb R/\mathbb Z)$ to real cohomology is its integral Bockstein, precisely the characteristic class. The same six triples span the wall cohomology by the circle and glide calculation. Choose this invariant representative of the lift.

Extend $\alpha$ from the single wall by a cutoff $\chi$ that decreases from one to zero inward. Add $d(\chi\alpha)$ to the field. With $dz$ last this gives $-\chi'\alpha\,dz$ at the lower end. Pair on the collar, using wall volume $1/4$ and bulk volume $1/16$. The coefficient change is **four times** each coefficient of $\alpha$. Each of the cycles below isolates one coefficient and has coordinate volume $1/2$. Thus the flux change modulo eight is **eight times** the Chern–Simons invariant modulo one on that cycle. This method uses a single global lift, so the six answers apply simultaneously.

**Four zero periods.** Use $yus,yut$ divided by $A$ at $x=v=0$, with $t=1/2,s=1/4$ respectively, and $xvs,xvt$ divided by $B$ at $y=u=0$, with $t=0,s=0$ respectively. Each is a mapping torus inverting two fibre circles. The magnetic curvature restricts to zero. In the first pair continuously turn off $U$ and in the second turn off $V$. Here is a flat deformation on each test cycle separately.

* In the magnetic block deform $k$ or $c$ to one in $\mathrm{diag}(e^{i\theta},e^{-i\theta},1)$. The glide inverts this torus and the remaining circle commutes with it.
* In $E_6$ turn off the three copies of $D$ through identical $\mathrm{diag}(1,e^{i\theta},e^{-i\theta})$. The glide $g_s^{-1}\tau$ takes this path to its inverse.
* Turn off the three copies of $S$ through identical real rotations about $(1,1,1)$. Complex conjugation and factor interchange preserve this path. Each of $J,SJ,S^{-1}J$ reverses its axis and conjugates the rotation to its inverse. The $s$-face transition $g_s$ commutes with the path.

All mapping-torus relations continue to hold. Flat variation leaves Chern–Simons constant since its derivative pairs the connection variation with the curvature. At the endpoint the character pulls from the two-dimensional quotient obtained by dropping that circle. Its three-period is zero. There is no requirement to deform the connection on the whole wall.

**Fractional period.** At the positive cone take the half cycle $\Sigma_{\rm small}$ with $t=s$ over $u,v$. Only $uvw$ survives from the closed basis. Section 2 and Appendix A of the manuscript compute its gauge invariant $h_{\rm small}$. Doubling gives $2h_{\rm small}=-1/3$ and tripling gives $3h_{\rm small}=1/2$ modulo one for $j=1$, so $h_{\rm small}=-1/6$. The contribution is $8h_{\rm small}=-4/3$ modulo eight. Here the collar calculation uses only the change from zero gauge character. The fixed magnetic and link terms were included in section 2 above.

**Nil period.** Take $u=v=s=0$ and divide the $x,y,t$ space by $B$ and the unit deck motions. The other glide takes this slice to $s=1/2$. Only $xyf$ survives. This is an oriented torus bundle around $B$ with fibre generators $Y,T$. Conjugation sends $Y$ to $T^2Y^{-1}$ and $T$ to $T^{-1}$. Its monodromy and an oriented intersection matrix on the fibre are
$$M_B=\begin{pmatrix}-1&0\\2&-1\end{pmatrix},\qquad J_2=\begin{pmatrix}0&1\\-1&0\end{pmatrix}.$$
Both $Y=A^2$ and $T$ have magnetic holonomy $c$ and trivial flat-factor holonomy. The flat factor pulls from the base circle. Diagonalize the remaining magnetic holonomy $J_m k$ in the upper block. The restriction is a line $L$, its inverse and a trivial line. Its instanton polynomial is $c_1(L)^2$ in the index-one magnetic embedding. Both fibre generators have line phase $1/2$ in turns.

To compute this square on a flat connection let $\ell$ be the line phase character. Its first Chern class is the integral Bockstein of $\ell$. The secondary square is $\ell$ evaluated on the torsion cycle dual to that Bockstein. Indeed a real lift of the phase cochain has integral coboundary representing $c_1$, and the phase cupped with this coboundary gives the flat square. On fibre torsion the dual cycle is characterized by linking with it giving the specified phases. To bound a fibre vector $a$ by a rational chain, sweep $(M_B-1)^{-1}a$ around the base. Intersect with another vector in a displaced fibre. This gives, up to orientation,
$$ (M_B-1)^{-{\rm T}}J_2=
\begin{pmatrix}1/2&-1/2\\1/2&0\end{pmatrix}\pmod{1}.$$
The torsion quotient is $(\mathbb Z/2)^2$. The first row gives both required phases, so the dual is $Y$. Its self-linking is $1/2$. The free base phase drops out. Thus this wall gives $g=4$ modulo eight before the parity change.


## 4. Close the integral cycle and measure its contribution to g

At $z=1/4$ start both paths at $(x,y)=(0,0)$. Run to $(0,1/2)$ and $(1/2,0)$, respectively. These paths miss the cones. In the fibre write $e_u,e_v,e_t,e_s$ for unit vectors and $d'=(e_u+e_v+e_t+e_s)/2$. It is a period there by the half-translation. Sweep the origin subtori $e_u\wedge d'$ and $e_v\wedge d'$ along the respective paths at constant fibre coordinates. Return the ends to the starting fibre using the inverse glides. As in the sector note the mismatches are $-e_u\wedge e_v$ and $+e_u\wedge e_v$. Therefore an integral closing three-chain in that fibre exists. It contributes nothing to any test with $dx$ or $dy$. The four mixed integrals on the two sweeps have magnitude $(1/2)(1/2)=1/4$. The $xyf$ integral is zero. These give four changes of $4$ modulo eight and zero change in $p'_3$.

The closing chain can contribute to $uvw$. Neither open sweep contributes, so compute just the closing volume. Project off $t$. The projected torus has unit-period coordinates
$$ a=u-s,\qquad b=v-s,\qquad c=2s,\qquad du\,dv\,ds=\tfrac12\,da\,db\,dc.$$
The initial two tori project with degree one to $b=0$ oriented by $da\,dc$, and $a=0$ oriented by $db\,dc$. On fibre coordinates the returns act by
$$ A^{-1}:(u,v,s)\mapsto(-u,v,1/2-s),\qquad B^{-1}:(u,v,s)\mapsto(u,-v,-s).$$
Thus the returned graphs are $b=1/2-c$ and $a=-c$ modulo one. More explicitly, the free coordinates on the tori transform as $(a,c)\mapsto(-a-1/2,1-c)$ and $(b,c)\mapsto(-b,-c)$. Both have degree one and preserve orientation. For $0\le c\le1$, fill the two graph differences by strips from zero to these heights. The orientations give opposite signs in $da\,db\,dc$. The seams at $c=0,1$ give opposite copies of the whole $a,b$ torus and cancel. Use oriented polyhedral chains with a common subdivision on the tori and seams. Equivalently, discrepancies of parametrization on each torus bound in that torus and contribute zero three-volume. Up to overall sign this filling has volume
$$\frac12\int_0^1\left[(1/2-c)-(-c)\right]dc=\frac14.$$
The projection of any actual integral closing chain differs from this filling by a closed integral three-cycle, of volume a multiple of $1/2$. Either overall sign therefore gives
$$\Delta g\equiv 16\,(1/4)=4\pmod{8}.$$
The half shift of $s$ in $A$ matters here. Keeping only the linear action on fibre homology would miss it.

## 5. Reach the tuple exactly

Add the sweep to the actual wall representative. Now all four mixed coefficients are $4$ modulo eight, $g$ is zero modulo eight, and $p'_3=-4/3$ modulo eight. The four half cycles of section 3 at generic interior $z$, the half Nil cycle at generic $z$, and the $e_u\wedge e_v\wedge d'$ cycle in the middle fibre supply the six independent steps. They pair with exactly one test apiece, by $1/2$ up to sign. Their relative duals preserve the wall and link characters, including the shift, since the doubled class changes by twice an integral class.

Starting with the equivalent representative $(4,4,4,4,0,-4/3)$, add eight times $(0,0,-1,-1,9996,1)$. This gives the displayed tuple with $p'_3=20/3$. Consequently
$$Q_s=10/3,\qquad n_1=n_2=2/3,\qquad g_{\rm eff}=79966.$$
The period labels stay fixed when the connection and the fields vary. See [the matching discussion](Offshell.md) for the change of frame.

**Scope.** The range argument allows arbitrary initial offsets. The calculation above gives a sufficient construction for the actual even choice. The odd fallback $(-16,20)$ has the same quotient transformation law and the same $n_2$. It is outside the coset generated here by the exhibited steps. Section 6 separately excludes the odd pair at the same fixed data without assuming these steps exhaust the lattice. The dynamical calculation never switches between parity choices.

Run `check_exact_flux.py` for the cone relations, glide signs, linking pairing, return graphs, closing volume and final steps. The geometric arguments are in this note, including the necessity test below. The code checks their algebra and arithmetic. For background on the use of currents for differential characters see Harvey and Lawson, *From Sparks to Grundles*, math/0306193.


## 6. Could the odd pair also occur at these same data?

**No, with the same wall and product link characters and the same value of $p'_3$.** Here is a necessity test separate from the sufficient construction in sections 1–5. We show that all integral changes at fixed $p'_3$ preserve the parity of $(p_2+p'_2)/4$. This extra step is needed to exclude the odd pair. The list of available steps alone only proves inclusion.

**Reduce the test to a graph.** Subtract two shifted fields with the same mod-two prescription and identical differential characters on every boundary component. This gives an ordinary orientation-twisted character trivial on the boundary. On any relative four-cycle with coefficients in the orientation line, differential Stokes gives the curvature period modulo one as the character on its boundary, hence zero. The real relative curvature class therefore lies in the image of integral relative cohomology. Any integral lift suffices. By integral relative duality the change is represented by an ordinary integral three-cycle $Z$ in the exterior. For its periods we may map it to the middle slice with the cone stabilizers retained. More precisely, take the interval cover before the glides and half-translation, include the excised sets again, and contract $z$ equivariantly to $1/4$. Use the homotopy quotient (multiply by a contractible free group space before dividing). On the free exterior this has the ordinary homotopy type. At the middle the half-translation is free and gives the torus lattice
$$\Lambda'=\mathbb Z^4+\mathbb Z d'.$$
Then divide by the two glides, keeping the order-two stabilizers at the base cones. All six test forms come from this space. We only need a necessary condition on the image of $Z$, so there is no need to lift arbitrary cycles back past the planes.

Triangulate the quotient $x,y$ surface with the cone points among its vertices. Over the interiors of its faces and edges the fibre is an ordinary four-torus. Relative to the inverse image of the edge graph, a three-cycle has one coefficient in $H_1(T^4)=\Lambda'$ per oriented face. This follows by excision, since crossing a relative two-disc with the fibre shifts homological degree by two. At each interior edge the two coefficients agree after transport and the orientation sign, since the cycle has no boundary. Thus they are one parallel vector that changes sign under each orientation-reversing glide. Only its $t,s$ components can survive. Pairing with $xyf$ and $xyw$ measures those components times the base area $1/4$, with a common choice of local orientation. The first integral vanishes at fixed $p'_3$, and the second vanishes because $4xyw=d(fw)$. Hence every face coefficient vanishes **integrally**, since the fibre lattice is free. Exactness for the pair now represents the class over the graph.

**Keep track of the cone vertices.** Edge coefficients are now in $H_2(T^4)=\bigwedge^2\Lambda'$. At an ordinary vertex their signed boundary sum vanishes. At a cone it may be a difference $(C_*-1)P$, where $C_*$ acts by $(-,-,+,+)$ in $u,v,t,s$. To check that this accounts for the entire kernel, translate the fibre origin to a fixed point of the cone motion in the middle torus. Use the lattice basis $d',C_*d',e_u,e_t$ (the sum of the first two is $e_t+e_s$, the difference $e_u+e_v$). The cone involution exchanges the first two circles, reverses the third and fixes the last. Give each circle one vertex and one edge. This product cell structure is preserved and its cellular differential is zero. Even where a fibre cell is reflected internally, its product with a free resolution cell has trivial stabilizer. In the homotopy quotient the resulting cellular complex therefore has only the group differential, preserving fibre cell degree. In particular the coinvariants of the two-cell group inject in degree two. This proves the kernel assertion, including torsion. Equivalently one may balance the edges by inserting a cone loop with coefficient $P$ and zero coordinate length.

**Evaluate the mixed periods.** Transport the balanced edge coefficients to a common basepoint $(0,0)$ along a tree. For each edge prepend the outward tree path, then return from its other end by the tree. The extra paths cancel in the sum by the vertex balances. In the lifted plane each resulting path ends at a deck image of the basepoint. For a mixed test such as $xvf$, the integral is the coordinate displacement in $x$ times the $vt$ minor of the transported two-cycle. With only one base tangent, the connection term $4x_{\rm coord}\,dy$ drops out. Vertices contribute zero. Thus we may replace paths by words with the same deck motion, accounting for the linear transport of the fibre coefficient at each letter. Unit base translations are squares of the glides. Signed contributions of inverse letters can be collected on the corresponding forward letter. This gives two total coefficients $P_A,P_B\in\bigwedge^2\Lambda'$ obeying
$$(A_*-1)P_A+(B_*-1)P_B=0.$$
In the order $u,v,t,s$, the signs are $(-,+,-,-)$ for $A_*$ and $(+,-,-,-)$ for $B_*$. In particular $P_{B,ut}=P_{B,us}=0$. Only $B$ has an $x$ displacement at the chosen basepoint. The two mixed integrals for the second pair are $\pm P_{B,vt}/2$ and $\pm P_{B,vs}/2$.

Any $P\in\bigwedge^2\Lambda'$ has the form $P_{\mathbb Z}+r\wedge d'$ with $P_{\mathbb Z}$ integral and $r\in\mathbb Z^4$. Thus $2P_{ij}=r_i-r_j\bmod 2$. Vanishing $ut,us$ minors imply $r_t=r_s\bmod 2$, hence $2P_{B,vt}=2P_{B,vs}\bmod 2$. Multiplying each mixed integral by 16 now gives
$$\Delta p_2\equiv\Delta p'_2\pmod 8.$$
The signs are immaterial because the changes are multiples of four. Starting from $(4,-4)$ one cannot reach $(-16,20)$ at these fixed data. The original proof could use whichever parity arose before the offsets were computed. This exclusion does not change its uniform stability estimates.

