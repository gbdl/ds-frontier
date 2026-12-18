# One wall interaction in the Casimir heat kernel

Consider the same virtual bulk particle that winds in the leading Casimir calculation. Allow it to interact once with the HW wall through a specified quadratic vertex. The particle still has to travel the full winding length. This is why the short-proper-time exponential survives.

We compute the term linear in $c_w$ in the one-loop energy of the light bulk multiplet. We take $c_w$ as an input. A calculation that integrates out wall fields to estimate $c_w$ is a separate matching calculation. If that matching takes a loop, using its result here is of two-loop order in the microscopic theory.

For the origin of the two terms in the boundary condition, and the same calculation at four and six derivatives, see [the comparison of lower orders](../LowerOrders.md). The driver [check_lower_orders.py](../check_lower_orders.py) checks all three proper-time results against reflection.

## Start with the winding in the manuscript

Split a translation into its normal distance $a=Z|j_z|>0$ and tangent displacement $\boldsymbol b$. Let $L^2=a^2+|\boldsymbol b|^2$. Its free heat kernel and leading contribution to the energy density are
$$K_0(s;a,\boldsymbol b)=\frac{e^{-L^2/(4s)}}{(4\pi s)^{11/2}},\qquad
\rho_{0,j}=-\frac{256}{2}\int_0^\infty\frac{ds}{s}K_0(s;a,\boldsymbol b).$$
The 256 comes from the spin-weighted sum on a Scherk–Schwarz translation. Local zero-length terms are separated when making this winding sum.

## What changes in the trace?

Write the Lorentzian interaction as
$$-\frac{c_w}{4\kappa_{11}^2 M_w^7}\int_{\partial}\sqrt{-\gamma}\,
\mathcal R_{abcd}\Box_\parallel^2\mathcal R^{abcd}.$$
For a transverse traceless graviton at a flat wall, the two linearized Riemann tensors supply four tangent derivatives. The two boxes supply four more. Factoring out the free kinetic normalization, the Euclidean quadratic form therefore has the boundary perturbation
$$\langle h,\delta D h\rangle=\frac{2c_w}{M_w^7}\int_{\partial} h(-\Delta_\parallel)^4h.$$
Here $h$ is the canonically normalized polarization. This expression also defines the insertion without having to interpret a delta function at the end of an interval.

All of $D$ occurs in the exponent. Differentiate under the trace, using cyclicity,
$$\delta\operatorname{Tr}e^{-sD}=-s\operatorname{Tr}(\delta D\,e^{-sD_0}),\qquad
\delta\Gamma_1=\frac12\int_0^\infty ds\,\operatorname{Tr}(\delta D\,e^{-sD_0}).$$
The second equality is for one real boson, with the winding or subtracted trace understood. The $s$ from differentiating the exponential cancels the $1/s$ in the log determinant. At the wall the even graviton kernel has two equal image terms, the path and its mirror. Total wall area divided by volume is $4/Z$. If the flat-wall superpartners share the graviton's change in reflection after factoring out their geometric parities, the translation sum gives
$$\boxed{\delta\rho_j=256\,\frac{8c_w}{Z M_w^7}\int_0^\infty ds\,(-\Delta_{\boldsymbol b})^4 K_0(s;a,\boldsymbol b).}$$
The Laplacian acts in **ten** tangent dimensions before we set the zero components of $\boldsymbol b$ to zero. The differentiated Gaussian is $24s^{-4}L_4^{(4)}(|\boldsymbol b|^2/4s)K_0$, with $L_4^{(4)}$ a generalized Laguerre polynomial. The exponential is unchanged. The integral can also be done by applying the derivatives to $\Gamma(9/2)/(4\pi^{11/2}L^9)$. For fixed shape $\delta\rho_j/\rho_{0,j}$ scales as $c_w/(M_w L)^7$.

## Where did the seventh power come from?

Fourier transform along the wall. If $q=|\boldsymbol q|$ is the Euclidean tangent momentum including the frequency, the insertion supplies $q^8$ and propagation supplies
$$\int_0^\infty\frac{ds}{\sqrt{4\pi s}}e^{-s q^2-a^2/(4s)}=\frac{e^{-a q}}{2q}.$$
The product is $\tfrac12 q^7 e^{-a q}$. The Fourier factor $e^{i\boldsymbol q\cdot\boldsymbol b}$ is present throughout. For the free log determinant the same proper-time integral with an extra $1/s$ is $e^{-aq}/a$. Taking the ratio *under the tangent Fourier integral* reproduces the reflection prescription, a multiplier $-4N c_w(q/M_w)^7$ with $N=2a/Z$ wall encounters. There is no growth at large positive $q$ for fixed $a>0$ once propagation is included.

## Size

At $M_w\ell_{11}=0.50$, take derivatives at $c_w=0$ on the original leading extrema. Energies here are in $M_4^2 D_{\rm ref}$ units, with the same Einstein-frame conversion as the manuscript.

| Location | Leading Casimir | Change per unit $c_w$ |
| --- | ---: | ---: |
| Minimum | $-0.998324$ | $+5.392\times10^{-8}$ |
| Volume saddle | $-0.192218$ | $+6.007\times10^{-9}$ |

Stationarity at both ends means their first-order displacements do not contribute to the first-order energy difference. Subtract the first change from the second and divide by the leading barrier $0.00102244$. For general $M_w$,
$$\left.\frac{1}{B_0}\frac{dB}{dc_w}\right|_0\simeq-4.686\times10^{-5}
\left(\frac{0.50}{M_w\ell_{11}}\right)^7.$$
This tests one analytic insertion in the leading flat translation sector, assuming the common supersymmetric reflection response. It does not determine the microscopic coefficient or extrapolate to a new threshold in the range of the integral. Other insertions, curved or flux-dependent effects and changes to other escape paths are outside this calculation.

Run `python -B winding_heat.py` from `VolumeBarrier/winding` with NumPy and SciPy. It uses the same leading extrema and lattice, does the Gaussian derivatives and proper-time integral, spot checks the quadrature, and compares the result with the reflection calculation. The two rows in the log for different image cutoffs test numerical convergence.
