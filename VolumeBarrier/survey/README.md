# Which higher derivative terms can change the barrier?

For a complete rebuild from this directory run `python -B ../rebuild_tables.py ../../new-integrals`. Use a new destination. The [package guide](../README.md) gives the individual commands. Generate both screens before checking or rendering the operator tables. If the first stationary solve stalls, the code retries with a numerical Hessian and checks the same gradient tolerance.

For the unit-coefficient changes through dimension eight see [the operator tables](Operators.md), [the short paper section and lookup](../paper-section/main.tex) and [the numerical checks](Value-checks.md).

For the comparison in Section 5.6, start with [the lower-order derivation and checks](../LowerOrders.md). The survey below also explores changes to already matched inputs.

For the current classification and the additional numerical tests, start with [Which low-dimension interactions are we testing?](Classification.md). In particular the incident OM5 flux square below is a diagnostic of a written term. The flat supersymmetry argument in [Amplitudes.md](Amplitudes.md) restricts varying it independently.

### How much does the barrier change per unit coefficient?

Use the **signed initial slope** for every entry in the first table. Add one term $cU$ to the same reference potential $V_0$. Let $m(c)$ and $s(c)$ be the moving minimum and the nearby volume saddle, and let $B(c)=V(s(c),c)-V(m(c),c)$. Write $m_0=m(0)$, $s_0=s(0)$ and $B_0=B(0)$. Then

$$S\equiv\frac{B'(0)}{B_0}=\frac{U(s_0)-U(m_0)}{B_0},
\qquad \frac{B(c)-B_0}{B_0}=cS+O(c^2).$$

A negative $S$ means that increasing $c$ initially lowers the barrier. We only need two evaluations of $U$ because both endpoints have zero gradient at $c=0$. At $c=+1$, $S$ gives the **first-order estimate** of the fractional change. We say explicitly when we also solved for the finite change at $+1$.

Throughout, $c$ is the dimensionless coefficient in the Lorentzian action, with $-1/(4\kappa_{11}^2)$ factored out. A term of inverse length dimension $d$ carries $\ell_{11}^{d-2}$ in the bulk, $\ell_{11}^{d-1}$ on the HW wall and $\ell_{11}^{d+3}$ on an OM5 plane. For example,

$$\Delta S_w=-\frac{c_w\ell_{11}^7}{4\kappa_{11}^2}\int_\partial\sqrt{-\gamma}\,
\mathcal R_{abcd}\Box_\parallel^2\mathcal R^{abcd}.$$

The reference extrema are calculated in seven lengths and three shears, after minimizing the exact flux component, at wall amplitude $b=0$. We use $B_0=0.00102244$ in units of $M_4^2 D_{\rm ref}$. $G=G_4$, $H=\iota_nG$ at the wall and $I=\mathrm{tr}(F_{ab}F^{ab})/4$. The form norms include the factorial. Each row isolates the stated contribution.

| Where the derivatives act | Initial slope $S$ | What was evaluated |
|---|---:|---|
| Bulk $(R_{ABCD}R^{ABCD})^2$ | $-1.82\times10^{-32}$ | smooth nil geometry |
| Bulk $R,G,\nabla G,\nabla R$ at eight derivatives | below $2\times10^{-31}$ in magnitude | per unit tensor contraction as defined in the calculation notes, smooth, at least four field factors |
| HW $\mathcal R_{abcd}^2, \lVert D H\rVert^2, (\lVert H\rVert^2)^2$ | $-7.53,-1.37,-2.75$, all $\times10^{-9}$ | separately, smooth geometry |
| HW $\mathcal R I, \lVert D F\rVert^2, \lVert H\rVert^2 I$ | $+2.95,-2.95,-5.91$, all $\times10^{-12}$ | separately, smooth geometry |
| HW $I^2$ | $-1.27\times10^{-14}$, $-1.37\times10^{-14}$ | direct and one wall gauge loop, respectively, selected translations, bosonic insertion |
| HW $\mathcal R_{ab}\langle\iota^a H,\iota^b H\rangle$ | $+1.24\times10^{-8}$ | localized array with nil twist and applied fluxes, including nonlinear dependence on $K$ |
| OM5 response to incident $G^2$, squared tide | $-1.08\times10^{-9}$, $-9.44\times10^{-11}$ | smooth flux, regular image tide, respectively, after removing own singular field |
| HW $\mathcal R\Box_\parallel^2\mathcal R$ evaluated directly | $-2.95\times10^{-34}$ | smooth geometry |
| HW $\mathcal R\Box_\parallel^2\mathcal R$ in the bulk loop | $-3.66\times10^{-7}$ | one insertion, with Riemann indices as above and flat SUSY reflection |
| Next two analytic powers $p^9,p^{11}$ in reflection | $+2.75\times10^{-10},+8.48\times10^{-12}$ | unit coefficient of $\mathcal R(-\Box_\parallel)^{3,4}\mathcal R$ with the corresponding power of $\ell_{11}$, local part at fixed subtraction |


For the wall operator displayed above, the derivatives can act on the slowly varying geometry or on a winding propagator. This explains the very different slopes for the two contributions. The winding contribution is an infrared effect. As a check, we solved again for the minimum and saddle at $c_w=+1$ in the potential with one reflection insertion. Both the finite fractional change and the initial slope round to $-3.66\times10^{-7}$.

### How large must the coefficient be to lower the barrier by a specified amount?

Now the **coefficient** is the answer. The second column below solves $B(c)=0.99B_0$. The last column gives the coefficient at which the tracked minimum and saddle meet. In both columns we follow the moving extrema in $V_0+cU$. The sign belongs to the action convention above. Roughly $-0.01/S$ predicts the coefficient for a 1% loss if the slope changes little. Near a merger the curvature vanishes, so extrapolating the initial slope is unreliable.

| Contribution varied alone | $c$ for 1% barrier loss | $c$ at formal merger |
|---|---:|---:|
| Bulk $(R_{ABCD}R^{ABCD})^2$, smooth direct term | $+5.52\times10^{29}$ | $+1.32\times10^{32}$ |
| HW $\mathcal R I$, smooth direct term | $-3.40\times10^9$ | $-5.86\times10^{11}$ |
| OM5 response to incident $G^2$ | $+9.32\times10^6$ | $+1.55\times10^9$ |
| HW $\mathcal R\Box_\parallel^2\mathcal R$, one reflection insertion | $+2.74\times10^4$ | $+4.73\times10^6$ |

These thresholds apply to the specified potential and this particular saddle. At the formal wall merger, keeping only one insertion is no longer trustworthy. Another mode could also become unstable earlier. As a separate check, the same wall vertex changes the static transverse traceless gradient form of superpositions up to $0.12/\ell_{11}$ by at most $1.82\times10^{-7}|c_w|$ of that form in the flat calculation. The sign that reduces this stiffness is opposite to the one that lowers the volume barrier.

### Already matched coefficients

Here we give effects at the stated physical input, separately from the comparison of free coefficients.

* The bulk four-particle $R^4$ vertex with its **known** amplitude gives $+1.53\times10^{-18}$ as a first-order fractional barrier contribution for the diagram in which both propagators wind by the supersymmetry breaking translation.
* With the linear phase in the measured length, $h_3=+\pi/4$ and $h_5=0$ in the outgoing convention, the cubic phase through three powers, with both endpoints re-solved, gives a finite fractional change of $-1.475\%$ in the translation calculation. Taking the other cubic sign gives $+1.48\%$. Including the positive cubic changes the $c_w$ slope from $-3.66\times10^{-7}$ to about $-3.63\times10^{-7}$, both divided by the original $B_0$. The matched vanishing of the fifth power in flat reflection leaves vertices starting at three fields to be checked.
* For orientation, increasing the leading gauge kinetic coefficient by about $0.60\%$ of its matched value, or shifting the negative OM5 tension upward by about $8.4\times10^{-7}$ of its magnitude at fixed charge, would remove this barrier in the respective artificial tests. These two numbers are fractional changes to already matched couplings.

### Why the localized fields matter

The four-derivative wall metric term alone on the localized monopole array has $S=-2.67\times10^{-3}$. At quadratic order the same flat supersymmetric two-point amplitude couples to the magnetic field. The two contributions cancel on the linear monopole. This uses common reflection for the polarizations after dividing out geometric parity. The spin lift changes the sign of the fermion around a supersymmetry breaking translation, so a common change of reflection survives the loop. For the nonlinear representative $\mathcal R_{abcd}^2-2|D H|^2$, the slope is about $+3\times10^{-9}$ on the warped pure monopole array. Restoring the twist and homogeneous fluxes gives about $-1.7\times10^{-9}$. Additional terms in the full nonlinear HW interaction need matching.

Among the effects evaluated with comparable coefficients, the first unknown **flat reflection** remains a useful one to check first. A complete bound would need the nonlinear wall and source couplings, the remaining winding diagrams and the variations in the coupled, warp-constrained fields. See [how the entries are obtained](Calculation.md) and the [numerical rows](screen-2200.csv).
