"""Compare manuscript equations and tables with the numerical run.

Round central values to the paper's precision and check inequalities in
their stated direction. Where a calculation uses an adopted EFT estimate,
agreement verifies its use in the calculation, not its physical validity.
"""
import contextlib
import io
import json
import math
from pathlib import Path
import re
import numpy as np

from paper_reports import line
from section5.paper_values import Paper, sig
from section5 import check_relaxation as relaxation
from section5 import check_finite_well as well
from section5 import check_minimum as model
from section5.check_short_packets import BULK_LOOP_COSTS
from section5.check_source_profiles import AXIAL_CUTOFF

if not __debug__:
    raise RuntimeError("Run manuscript comparisons without Python optimization.")

structures = json.loads(Path(__file__).with_name("paper_equations.json").read_text())


def compare_displays(tex, reports, echo=False):
    p = Paper(tex)
    paper = {}
    for name, (env, formula, signs) in structures.items():
        values = p.eq(name[3:], formula, env=env)
        assert all(x > 0 for x in values), name
        paper[name[3:]] = tuple(s * n for s, n in zip(signs, values, strict=True))
    rows = {}

    def agree(k, *expected, method):
        np.testing.assert_allclose(paper[k], expected, rtol=1e-13, atol=0, err_msg=k)
        rows[k] = method, expected

    def validate(k, ok, method, *values):
        assert ok, (k, values, paper[k])
        rows[k] = method, values

    fit = next(r for cmd, r in reports.items() if cmd.startswith("check_spectrum"))
    X, Y, U, V, F, W, Z, dx, dy, dw, b = map(
        float, [s for s in fit if s.startswith("Unrounded fit")][-1].split()[-11:]
    )
    pi, q = math.pi, model.Q
    mass = (X * Y * U * V * F * W * Z / (8 * (2 * pi) ** 8)) ** 0.5
    a = 4 * F / (X * Y)
    ell = 8 * q / (U * V * F * Z)
    k = 2 * pi / X
    Q = 2 * k
    hh = a * ell
    detune = a / ell
    mass_f, h, hm, vmin = map(
        float, line(reports["physical_scales.py"], "M4, H, H/M4, V/M4^4:")
    )
    gamma = -5 / 6 + dw * W / F
    pairs = [
        (2 * pi * math.hypot(n / F, (m - gamma * n) / W), n, m)
        for n in range(20)
        for m in range(-20, 21)
        if (n + m) % 2
    ]
    susy, n, m = min(pairs)
    # All omitted pairs have at least one component larger than this result.
    assert 2 * pi * 20 / F > susy and all(
        2 * pi * (21 - abs(gamma * j)) / W > susy for j in range(20)
    )
    assert (n, m) == (5, -4)
    agree(
        "susy-scale",
        sig(susy),
        sig(susy / mass),
        sig(susy / k, 2),
        sig(susy / h, 2),
        method="dual lattice minimum",
    )
    p.read(r"$(n_t,n_s)=\pm(@,@)$", n, m)
    agree(
        "flux-to-lightest-momentum",
        sig(a / k, 2),
        method="evaluate with stationary lengths",
    )
    assert sig(a / k, 2) == sig(ell / k, 2)
    agree("leading-source-amplitude", sig(hh / Q**2, 2), method="a times ell_B / Q²")
    agree(
        "transverse-profile-rms",
        sig(X),
        sig(Y * hh**0.5 / (4 * pi), 2),
        method="evaluate RHS estimate",
    )
    p.read(
        r"\frac{@}{\pi(@)}\simeq@.",
        round(F),
        sig(X),
        sig(F / (pi * X), 2),
        label="eq:transverse-profile-rms",
        passage=True,
    )
    agree("wall-profile-rms", sig(1 + 2 * pi * Z / Y), method="1 + 2π Z / Y")
    # RMS of h_x by integration over the period (polynomial of degree four).
    nodes, weights = np.polynomial.legendre.leggauss(5)
    rms = hh * X**2 * np.sqrt(weights @ ((1 / 96 - nodes**2 / 32) ** 2) / 2)
    force = 2 * model.D_REF / Q**2
    agree(
        "long-mode-rms-response",
        sig(force, 1),
        sig(rms, 2),
        sig(force * rms, 1),
        method="polynomial RMS and order-of-magnitude response",
    )
    E = 2 * q / (3 * Z * (X * U) ** 2)
    agree("HW-mean-energy", sig(E, 2), method="evaluate homogeneous energy")
    agree(
        "HW-normal-energy-change",
        sig(E, 2),
        sig(E * (Z / 2) ** 2, 1),
        method="multiply by squared interval length",
    )
    agree(
        "scaled-kk-amplitudes",
        sig(model.D_REF**0.5 * model.L_REF[0] / (2 * pi)),
        method="normalization from D* and reference X",
    )
    LD = lambda d: (4 * pi) ** (d / 2) * math.gamma(d / 2)
    kap = (2 * pi) ** 8 / 2
    lam = 2 * (2 * pi) ** 7
    agree(
        "bulk-loop-scale",
        *[
            sig(x, 2)
            for x in (
                (LD(11) / 256 / kap) ** (1 / 9),
                (LD(10) / 16 / 248 / kap) ** (1 / 9),
                (LD(10) / 16 / 30 / lam) ** (1 / 6),
            )
        ],
        method="evaluate loop estimates in ell_11 units",
    )
    bar = reports["check_barrier.py"]
    vol, height = map(float, line(bar, "Reference volume ratio, barrier / minimum"))
    agree("volume-barrier-ratios", sig(vol), sig(height), method="saddle solver")
    ends = " ".join(
        line(bar, "Winding / barrier at paper wall scale, minimum then saddle")
    ).strip("[]")
    agree(
        "wall-winding-endpoints",
        *[sig(float(x)) for x in ends.split()],
        method="winding response at minimum and saddle",
    )
    agree(
        "wall-operator-scaling",
        sig(a**4 / (Z * 0.5**3 * height * vmin * mass**2), 2),
        method="evaluate scale estimate",
    )
    kc = float(
        next(x.split()[1] for x in reports["code/check.py"] if x.startswith("cutoff "))
    )
    agree(
        "cubic-reflection-estimate",
        kc,
        kc,
        sig(pi / 4 * (kc**3 + 2 * kc**2 / round(Z / 2)), 2),
        method="evaluate with actual cutoff",
    )
    runs = reports["run_checks.py"]
    lo, hi = map(
        float, re.findall(r"\d\.\d+", next(x for x in runs if " <= K_* <= " in x))
    )
    mismatch = float(line(runs, "RMS(P_* - K_* P0) / |P0| <=")[0])
    mcap, kl, kh = paper["eftprofilebounds"]
    validate(
        "eftprofilebounds",
        0 <= mismatch < mcap and 0 < kl < lo <= hi < kh,
        "compare profile enclosures",
        lo,
        hi,
        mismatch,
    )
    mid, rad = paper["inverse-trial-warp"]
    dev = max(abs(1 / kh - mid), abs(1 / kl - mid))
    validate("inverse-trial-warp", dev < rad, "invert printed interval", dev)
    for key in ["efttoybounds", "efttoydrop"]:
        agree(
            key, kh, method="coefficient from upper K bound and completing the square"
        )
    _, _, bb, ba, ab, aa = p.eq(
        "kk-direct-bounds",
        r"j=\begin{pmatrix}@\\ @\end{pmatrix}, M=\begin{pmatrix}@&@\\ @&@\end{pmatrix}.",
    )
    agree(
        "coupled-shift-inequalities",
        -ba,
        bb,
        -ab,
        aa,
        method="rearrange checked matrix inequalities",
    )

    with contextlib.redirect_stdout(io.StringIO()):
        v = relaxation.run(relaxation.MOTION)
    pb, pa, pm, pfloor = paper["reduced-stiffness-estimate"]
    least = np.linalg.eigvalsh([[pb, -pm], [-pm, pa]])[0]
    validate(
        "reduced-stiffness-estimate",
        pb <= v.B and pa <= v.A and v.cross <= pm and pfloor < least,
        "outward rounding and smaller eigenvalue",
        v.B,
        v.A,
        v.cross,
        least,
    )

    def term(prefix):
        raw, _, adopted = line([x.strip() for x in runs], prefix)
        assert float(raw) <= float(adopted)
        return float(raw), float(adopted)

    overlap, _ = term("bulk: mismatch terms")
    c0, c1 = paper["force-overlap-estimate"]
    validate(
        "force-overlap-estimate",
        0 < overlap <= c0 * 1000 <= c1,
        "checked force enclosure and ppm normalization",
        overlap,
    )
    bounds = [
        term(x)[1]
        for x in (
            "bulk: mismatch terms",
            "bulk: change of frame",
            "bulk: wall stress",
            "bulk: Einstein normalization",
        )
    ]
    bs = sum(bounds)
    ws = sum(
        term(x)[1]
        for x in ("warp: bulk and wall stress", "warp: Einstein normalization")
    )
    agree(
        "eftclassicalforcesparts",
        *bounds,
        bs,
        method="four outward force bounds and sum",
    )
    agree(
        "eftclassicalstiffness",
        bs,
        relaxation.BULK,
        method="same force sum and stiffness after losses",
    )
    agree(
        "eftclassicalbulkchange",
        -bs,
        relaxation.BULK,
        bs,
        relaxation.BULK,
        method="complete square with checked force and stiffness",
    )
    mag, induced = [
        term(x)[1] for x in ("wall: magnetic term", "wall: induced bulk flux")
    ]
    ceil = lambda x, den: math.ceil(x * den) / den
    norm = math.hypot(bs, ws)
    agree(
        "short-mode-slope-estimates",
        bs,
        ws,
        ceil(norm, 1000),
        v.init_bulk,
        mag,
        induced,
        mag + induced,
        v.init_wall,
        method="separate force bounds and Euclidean sum",
    )
    assert norm < ceil(norm, 1000) < v.init_bulk and mag + induced < v.init_wall

    agree("short-mode-displacement-check",
          *v.bulk_drive.operands(), *v.wall_drive.operands(),
          method="inputs to the two executed displacement expressions")
    f1 = f2 = v.gain
    du, da = v.bulk_drive.bound(1), v.wall_drive.bound(1)
    sf, pu, cap, rad1, sa, pa, lim, rad2 = paper["eftshortwavedisplacements"]
    validate(
        "eftshortwavedisplacements",
        f1 == sf
        and f2 == sa
        and du <= pu + 1e-14
        and da <= pa
        and f1 * pu < cap < rad1 == v.short_bulk
        and f2 * pa < lim < rad2 == v.short_wall,
        "outward bounds and tested radii",
        du,
        da,
        f1 * pu,
        f2 * pa,
    )
    agree(
        "eftlongdisplacements",
        v.mixing,
        v.long_wall,
        v.physical,
        ceil(v.u, 100),
        v.long_bulk,
        relaxation.WALL,
        ceil(v.a, 100),
        v.long_wall,
        method="executed long displacements with caps rounded up",
    )
    hw1, hw2, om1, om2 = map(
        float, line(runs, "HW cubic, HW higher, OM5 flux, OM5 tide")
    )
    hw = ceil(hw1, 1000) + ceil(hw2, 1000)
    om = ceil(om1, 1000) + ceil(om2, 1000)
    loops = float(sum(BULK_LOOP_COSTS))
    agree(
        "eft-packet-bulk",
        0.9,
        -hw,
        -om,
        -loops,
        0.9 - hw - om - loops,
        method="source estimates rounded up separately, adopting stated loop costs",
    )
    agree(
        "eftappendixsum",
        v.matched,
        v.short_cap,
        v.extra,
        method="final budget components, including low-momentum loops and allowance",
    )
    p.eq(
        "eftappendixsum",
        r"\frac{|\mathcal V_{\rm rel}(\phi)-\mathcal V_0(\phi)|}{10^{-6}\mathcal D(\phi)}\lesssim@+@+@+@+@<@.",
        v.matched,
        v.short_cap,
        v.long_energy,
        v.ir,
        v.extra,
        v.total,
    )
    assert (
        v.matched + v.short_cap + v.long_energy + v.ir + v.extra
        < v.total
        == well.EFT_PPM
    )
    agree("trial-direct-fit", AXIAL_CUTOFF, method="cutoff consumed by profile sum")
    assert paper.keys() == rows.keys(), paper.keys() - rows.keys()
    p.eq(
        "eftwelltest",
        r"""
        &\mathcal V_0(\phi)-\epsilon(\phi)>0
        &&\text{throughout the neighborhood},\\
        &\mathcal V_0(\phi_{\rm edge})-\epsilon(\phi_{\rm edge})
        >\mathcal V_0(\phi_{\rm trial})+\epsilon(\phi_{\rm trial})
        &&\text{for each boundary point}.""",
        env="align",
    )
    (printed,) = p.read(r"Both comparisons hold for $\epsilon(\phi)=@\mathcal D(\phi)$")
    for grid, claim in (("Existence", printed), ("Vacuum", v.total * 1e-6)):
        prefix = f"{grid} grid (allowance, centers, first, last, transverse radius):"
        eps, count, first, last, radius = map(float, line(runs, prefix))
        if not math.isclose(claim, eps, rel_tol=1e-14, abs_tol=0):
            raise ValueError(f"{grid} grid tested {eps*1e6:g} ppm but the manuscript "
                             f"comparison requires {claim*1e6:g} ppm")
        p.read(r"soft displacement ranges from $@$ to $@$.", first, last)
        p.read(r"lie in a ball of radius $@$. The calculation uses @ expansion centers",
               radius, count)
    (fraction,) = p.read(r"where $B_{\min}$ is at least $@$ times the homogeneous field strength seen by this charge.")
    (calculated,) = line(runs, "Matched magnetic fraction, mean-frame lower bound:")
    assert 0 < fraction <= float(calculated) <= 1, "magnetic orbital scale"
    transcript = runs
    margin = float(
        line(transcript, "Minimum beta-face gain in ppm of local Casimir >=")[0]
    )
    gain = math.floor(margin)
    cost = 2 * printed * 1e6
    p.read(r"leave the boundary at least $@-@=@$ ppm", gain, cost, gain - cost)
    p.read(
        r"""energy in the fixed unit $10^{-6}D_\star$, with
         $D_\star=@\lp^{-2}$. The band is the homogeneous energy plus or minus
         $\epsilon=@\mathcal D$""",
        sig(model.D_REF, 6),
        printed,
        label="fig:om5well",
        env="figure",
        passage=True,
    )
    p.read(r"$(p_1,p_2,p'_1,p'_2,g)=(4,4,-4,-4,@)$.\footnote", model.G_EFF + 2)
    p.read(r"through a KK scale $@/\ell_{11}$", kc)
    p.read(r"$\Lambda_{\rm short}=@/@$", 1.80, 0.83)
    assert v.inverse == 1.80 / 0.83
    uv = {}
    for name in ("B (Riem2)^2", "Q winding"):
        power, planck, scaled = map(float, line(bar, name))
        uv[name] = sig((planck / scaled) ** (1 / power), 2)
    p.read(
        r"""The last column uses $M_{\rm UV}=@/\lp$ in the bulk and $@/\lp$
         on the wall. It follows from the preceding column by multiplying by
         $(M_{\rm UV}\lp)^{-p}$.""",
        *uv.values(),
    )
    p.eq(
        "WilsonSlope",
        r"""
        S_i\equiv\left.\frac{1}{B_0}\frac{\partial B}{\partial c_i}\right|_{c=0}
        =\frac{U_i(s)-U_i(m)}{B_0},\frac{B-B_0}{B_0}=\sum_i c_i S_i+O(c^2).""",
    )

    # Four displays use powers of ten with no decimal point.
    def power(x):
        return "10^{" + str(round(math.log10(x))) + "}"

    budget = sig(v.total * 1e-6)
    p.read(
        r"""
        \bigl|\mathcal V_{\rm rel}(\phi)-\mathcal V_0(\phi)\bigr|
        \lesssim@\mathcal D(\phi)<\epsilon(\phi)=@\mathcal D(\phi).
        """,
        budget,
        printed,
        label="eq-satisfies-bound",
    )
    rows["eq-satisfies-bound"] = (budget, printed)
    assert budget < printed
    pq = (q * model.G_EFF / (X * Y * F * Z) - ell * dx * dy) / Q
    hq = hh / Q**2
    p.eq(
        "kk-response-estimate",
        r"\frac{P_0^2|h_Q|}{Q^2}\sim(@)^2(@)\sim" + power(pq * pq * hq) + ".",
        sig(pq, 1),
        sig(hq, 1),
    )
    rows["kk-response-estimate"] = (pq, hq, pq * pq * hq)
    radius_sq = hh * (Y / (4 * pi)) ** 2
    p.eq(
        "fractional-profile-excess",
        r"""
        \frac{E_{\rm excess}}{|\mathcal P_0|_0^2/4}\simeq
        \avg{(h-h_x)^2}\le r^2\simeq@.""",
        sig(radius_sq, 1),
    )
    rows["fractional-profile-excess"] = radius_sq
    fraction = a**8 / (4 * uv["B (Riem2)^2"] ** 6 * height * vmin * mass**2)
    p.eq(
        "bulk-operator-scaling",
        r"""
        \frac{|U_i(m)|}{B_0}\sim\frac{a^8}{4M_{\rm UV}^6(B_0/M_4^2)}
        \sim""" + power(fraction) + ".",
    )
    rows["bulk-operator-scaling"] = fraction
    from itertools import product
    from section5.paper_values import compact, number

    def keyed(pairs):
        items = {}
        for key, *fields in pairs:
            assert key not in items, f"Duplicate {key}"
            items[key] = tuple(fields)
        return items

    slopes = {}
    for text in reports["check_lower_orders.py"]:
        cells = text.split()
        if cells and cells[0] in ("4", "6", "8"):
            d, curv, flux, net, winding = map(float, cells)
            assert sig(curv + flux) == sig(net)
            key = f"$Q_{int((d-4)/2)}$"
            assert key not in slopes
            slopes[key] = d, sig(curv), sig(net), sig(winding)
    data = p.rows("& $d$ & Curvature alone & Curvature plus flux & Winding")
    assert len(slopes) == 3 and keyed((k, *map(number, v)) for k, *v in data) == slopes
    p.read(r"The table gives $S_i$ per unit coefficient at $M_{\rm UV}=@/\lp$.", 1)
    curv, net = slopes["$Q_0$"][1:3]
    (row,) = [s for s in reports["check_lower_orders.py"] if s.split()[:1] == ["4"]]
    p.read(
        r"""For example, in the first row the curvature term contributes about $@$
       and the flux term about $@$. Their sum, calculated before rounding, is only $@$.""",
        curv,
        sig(float(row.split()[2])),
        net,
    )

    orbits = {}
    types = {}
    for i, j in product(range(4), repeat=2):
        key = ("Botheven", "Oneodd", "Bothodd")[i % 2 + j % 2]
        orbit = frozenset(
            ((s * i + t) % 4, (s * j + t) % 4) for s, t in product((-1, 1), (0, 2))
        )
        orbits.setdefault(key, set()).add(orbit)
        half_fibre = (2 * i % 4, 2 * j % 4) == (0, 0)
        endpoint_fold = (2 * i % 4, 2 * j % 4) == (2, 2)
        ends = (
            ("Wall to OM5 link" if endpoint_fold else "Wall to wall")
            + ", "
            + ("quotient half-fibre" if half_fibre else "full fibre")
        )
        # Orientation at the zero of the two sine functions.
        info = compact(ends), "$-$" if (i + j) % 2 else "$+$"
        assert types.setdefault(key, info) == info
    expected = {k: (str(len(val)), *types[k]) for k, val in orbits.items()}
    assert keyed(p.rows(r"Labels & Components & Ends & Sign in $\Lambda$")) == expected

    # The test form complements the flux legs, up to orientation.
    flux_eq = p.block("eq:generalflux", "align")
    vector = (
        flux_eq.split(r"\bigl[")[1]
        .split(r"\bigr]")[0]
        .replace(r"\\", "")
        .replace("&", "")
    )
    actual = {}
    wrap = lambda s: "$" + s + "$"
    for term in vector.split("+"):
        key, rest = term.split(r"\dd", 1)
        legs = rest.replace(r"\wedge", "").replace(r"\dd", "").replace(" ", "")
        legs = legs.replace("f_N", "f").replace("s", "w")
        assert wrap(key) not in actual
        actual[wrap(key)] = legs
    printed = keyed(
        p.rows(
            r"Coefficient & Triple multiplying $dz$ in $G_4/q$ & Complementary test form"
        )
    )
    assert actual.keys() == printed.keys() and len(printed) == 6
    for k, legs in actual.items():
        first, second = printed[k]
        assert first == wrap(legs)
        assert second.startswith("$") and second.endswith("$")
        assert sorted(legs + second[1:-1]) == sorted("xyuvfw")
    if echo:
        print("Three additional tables agree.")
    return rows
