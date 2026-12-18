# Reproducing a row

For a complete rebuild from this directory run `python -B ../rebuild_tables.py ../../new-integrals`. Use a new destination. The [package guide](../README.md) gives the individual commands. Generate both screens before checking or rendering the operator tables. If the first stationary solve stalls, the code retries with a numerical Hessian and checks the same gradient tolerance.

Run these commands in this directory with Python 3, NumPy and SciPy. The first uses the saved numbers. The second repeats the integrations with one BLAS thread.

    python -B verify_operator_values.py --saved
    python -B verify_operator_values.py

For the static contractions, flat amplitude and related checks, run `python -B verify_classification.py`. The signed flat phase slopes also appear in `screen-2200.csv` from `survey.py`. To refresh the readable tables after rebuilding, run `python -B render_values.py` and then `python -B print_values.py`. The latter preserves the short manuscript fragment as the main body of the standalone document and appends the tables.

## One signed calculation

Use the sign and prefactor in [the paper](../paper-section/main.tex). Find the leading minimum and the adjacent saddle in `ref(2200)`. The flux integers do not change. On the wall use the positive-$z$ convention for $H$. For example $Q_2$ is the squared rough Laplacian of the Riemann tensor minus twice the squared rough Laplacian of $D H$, after tangential integration by parts. The latter still has the factor $1/3!$. Integrate each using $K^{1/3}$ times the reference area and the Einstein-frame factor. [The paired data](paired-2200-12.csv) give, directly in barrier units,

$$
 U(m)/B_0=-5.05410\times10^{-13},\qquad
 U(s)/B_0=-4.71159\times10^{-14}.
$$

The second minus the first is $+4.58294\times10^{-13}$. This is the direct contribution. The separate straight-translation response to the same transverse graviton normalization is $-3.66083\times10^{-7}$. The former is sensitive to how the flat operator is extended to a curved wall. The latter uses the same flat amplitude for every polarization after the parity transformation. The known periodic supertrace cancellation has already been made. See [the Casimir calculation](Calculation.md).

`paired.py` differentiates the orthonormal-frame tensors in `classify.py`. Its connection acts on every tensor index, including the first derivative index when taking the rough Laplacian. It integrates the products of the derivatives of $\log K$ first, then contracts them with the field coefficients. Reflection in each of the four coordinates removes the odd integrands. The order-10 and order-12 estimates for the direct $Q_2$ sum are $4.5830104$ and $4.5829405$ in units of $10^{-13}$. The independent scalar contractions in `signed_products.py` use only $K$ and its first derivatives. The check compares the overlapping entries with the tensor calculation.

## One upper estimate

For $\mathcal R H^2$ on the wall the norm integrals at $m,s$, divided by $B_0$, are $2.65410\times10^{-7}$ and $3.31057\times10^{-8}$. Adding gives $2.986\times10^{-7}$ rounded up. The factor for a literal contraction here is at most $10\times 3!=60$. The ten allows two internal traces of the Riemann tensor. The six removes the two factors of $1/\sqrt{3!}$. This gives the broader $1.80\times10^{-5}$ entry. For the actual indexed Riemann contraction there is no self-trace, so this generic factor deliberately overestimates. The separate tensor calculation gives $+1.10\times10^{-7}$. The two estimates bound a single term. If the action contains several terms, keep all their numerical multipliers.

In `catalogue_values.py`, choose a row by sector, dimension, product and the list of derivative counts on the factors. For example the two $D^2(G^2)$ plane rows have derivative counts (0,2) and (1,1). No normal integration by parts relates them. Each row keeps $m$ and $s$ separately. The reader prints the larger sum over derivative distributions. A zero from the Cartan field, reflection or the flat external factor is a statement about this evaluation. Only symmetry or matching of the underlying action restricts the coefficient.

* **Smooth bulk.** Use the uniform applied flux and the nil curvature. The nil connection rotates three axes, with angular generators of size $|a|/2$, $a=4F_{\rm length}/(XY)$. On a rank-$k$ tensor the largest spin is at most $k$, hence one derivative in norm costs at most $|a|\sqrt{k(k+1)}/2$. Repeat on the new rank. This table does not integrate a singular self-field.
* **Wall.** Obtain derivatives of the rectangular periodic Green function from its heat kernel. For short proper time sum the nearby images. For long proper time sum Fourier harmonics. Differentiate the Gaussians analytically. Form norms of the symmetric partial derivatives through order eight. Apply the product and chain rules with absolute coefficients. In an orthonormal frame, adding a covariant derivative to a rank-$k$ tensor costs at most the norm of its frame derivative plus $k\lVert\omega\rVert\lVert T\rVert$. For curvature use the two frame derivatives of the connection, two connection products and the frame commutator term. The same computation with five base directions includes the normal derivatives in the ambient table. Only the stated Yang–Mills term supplies the separate second fundamental form there.
* **Plane.** Subtract the free five-dimensional self kernel before taking the coincident limit. Keep the other images and the constant subtraction that defines the periodic Green function. Above second order the highest derivative of $K$ entering a *single-factor scalar* has only normal indices. A volume form kills the symmetric derivative, and a trace is a derivative of the constant Laplacian. Remove just this zero contribution before bounding the rest. At $m$ one finds $K_{\rm reg}=0.9922723$ and $|\partial^2 K_{\rm reg}|^2=1.10495\times10^{-14}$ in $\ell_{11}=1$ units.

The last two quadratures differ by less than $2.7\times10^{-5}$ relative in any nonzero endpoint integral or sum. Changing the translated-image cutoff as well gives a difference below $7\times10^{-4}$ in the direct estimate tables. This tests numerical convergence on the specified fields. It says nothing about the size of omitted interactions. The numbers 1450 and 2200 label a cutoff on **image lengths in the reference lattice**, not an ultraviolet cutoff on particles.
