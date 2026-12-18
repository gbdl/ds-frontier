"""Compare the manuscript to reports generated in the current reproduction."""
import re

from section5.paper_values import Paper, compact, number, sig


def line(report, prefix):
    hits = [s[len(prefix):].split() for s in report if s.startswith(prefix)]
    assert len(hits) == 1, f"Expected one report line starting {prefix!r}"
    return hits[0]


def compare_barrier_tables(tex, reports):
    paper = Paper(tex)
    operators = {
        "B (Riem2)^2": r"$(R_{ABCD}R^{ABCD})^2$",
        "B G8": r"$|G_4|^8$",
        "B (dG2)^2": r"$(|\nabla G_4|^2)^2$",
        "Riem.HH": r"$\mathcal R_{abcd}\mathcal H^{ab}{}_{e}\mathcal H^{cde}$",
        "H2.H2": r"$|\mathcal H|^4$",
        "R.I": r"$\mathcal R I$",
        "I2": "$I^2$",
        "Q background": "$Q$ on the background",
        "Q winding": "$Q$ in the winding sum",
    }
    wall = reports["check_barrier.py"]
    i, = [i for i, s in enumerate(wall)
          if s.split() == "Term p Planck scale paper scale".split()]
    expected, uv = {}, {}
    for s in wall[i+1:i+1+len(operators)]:
        name, power, planck, scaled = s.rsplit(None, 3)
        assert name in operators and name not in uv, s
        sector = "Smooth bulk" if name.startswith("B ") else "HW wall"
        key = compact(sector), compact(operators[name])
        power, planck, scaled = int(power), float(planck), float(scaled)
        expected[key] = power, sig(planck), sig(scaled)
        assert power > 0 and planck*scaled > 0, f'Invalid slope scaling for {s}'
        # S(paper) = S(Planck) / (M_UV ell_11)^p.
        uv[name] = sig((planck/scaled)**(1/power), 2)
    assert uv.keys() == operators.keys(), "Incomplete slope report"
    printed = {}
    sector = None
    for cells in paper.rows(r"& Interaction & $p$ & $S_i$ at $1/\lp$ & $S_i$ at the scales above"):
        heading, op, *values = cells
        sector = heading or sector
        key = sector, op
        assert key not in printed, f"Duplicate barrier row {key}"
        printed[key] = tuple(map(number, values))
    check_rows("slopes", printed, expected)

    db, = line(reports["check_finite_bulk.py"], "Finite bulk fraction")
    dw, = line(wall, "Finite change in percent at unit wall action coefficient")
    expected = {}
    for fold, op, label, change in [
        ("smooth bulk", "B (Riem2)^2", operators["B (Riem2)^2"]+" on the smooth bulk", float(db)),
        ("wall winding", "Q winding", operators["Q winding"], float(dw)/100),
    ]:
        merger, *_ = line(reports["check_mergers.py"], fold+" cut 2200 c =")
        expected[compact(label)] = uv[op], sig(change), sig(float(merger))
    printed = {}
    header = r"Contribution & $M_{\rm UV}\lp$ & $\Delta B/B_0$ at $c_i=1$ & $c_i$ at merger"
    for key, *cells in paper.rows(header):
        assert key not in printed, f"Duplicate merger row {key}"
        printed[key] = tuple(map(number, cells))
    check_rows("mergers", printed, expected)
    print("Barrier tables agree by sector, operator, UV scale and column at printed precision.")


def check_rows(name, printed, expected):
    assert printed.keys() == expected.keys(), (name, "missing", expected.keys()-printed.keys(),
                                               "unexpected", printed.keys()-expected.keys())
    for key, values in printed.items():
        assert values == expected[key], (name, key, "printed", values, "expected", expected[key])


def compare_scales(paper, report):
    mass, h, hm, _ = map(float, line(report, "M4, H, H/M4, V/M4^4:"))
    k, km, ratio, _ = map(float, line(report, "k_x, k_x/M4, k_x/H, first spin-2:"))
    _, r4, r7, *_ = line(report, "a, R4, R7, Nil sectional curvatures:")
    _, _, flux, wall = map(float, line(report, "ell_B, xy component, homogeneous flux norm, wall factor:"))
    paper.eq("weakfieldscales", r"""
        \text{de Sitter scalar curvature}&\lp^2 R_4=12(H_4\lp)^2\simeq@,\\
        \text{Nil scalar curvature}&\lp^2 R_{7,0}=-\tfrac12(\lp a)^2\simeq@,\\
        \text{Bulk four-form}&\lp|G_{4,\rm hom}|\simeq@,\\
        \text{Wall magnetic field}&\lp^2(F_m)_{\hat x\hat u}=\frac{2\pi\lp^2}{XU}V_m\simeq@V_m .
        """, *map(sig, (float(r4), float(r7), flux, wall)), env="align")
    paper.read(r"is $M_4\lp\simeq@$.", sig(mass))
    paper.eq("hubble-units", r"""
        H_4/M_4&\simeq@, & H_4\lp&\simeq@,\\
        k_x/M_4&\simeq@, & k_x\lp&=2\pi\lp/X\simeq@.\label{eq:kk-momentum-units}
        """, *map(sig, (hm, h, km, k)), env="align")
    paper.read(r"$k_x/H_4\simeq@$.", sig(ratio))
    masses, = re.findall(r"Seven length mass estimates / H: \[([^\]]+)\]", "\n".join(report))
    first, *middle, last = map(float, masses.split())
    assert len(middle) == 5
    paper.read(r"$m/H_4\simeq(@,@,@,@,@,@,@)$ in this seven-dimensional subspace",
               sig(first), *map(round, middle), sig(last))


def compare_flux(paper, report):
    # Each split reports energies in units of 10^-36.
    def energies(g):
        values = [float(s.split()[2])*1e-36 for s in report if s.startswith(f"step {g} ")]
        assert len(values) == 2, f"Expected both winding splittings for g={g}"
        return values

    for lo, hi, base, up in zip(*map(energies, (79856, 79864, 79968, 79976))):
        paper.read(r"$g=@$, one step to $g=@$ raises $V_{\mathrm{ref,min}}/M_4^4$ by $@$",
                   79968, 79976, sig(up-base))
        paper.read(r"""consecutive values $g=@$ and $g=@$ give $V_{\mathrm{ref,min}}/M_4^4 =
                   @$ and $@$, respectively. The local spacing at this crossing is therefore
                   $@$ in Planck units.""", 79856, 79864, sig(lo), sig(hi), sig(hi-lo))


def compare_trial(paper, report):
    tree, cas, tail, error = map(float, line(report,
        "Tree, retained Casimir magnitude, winding tail, localization error"))
    assert 0 <= tail+error < 4.4e-9
    paper.read(r"""At the start the homogeneous classical squares give $@$ and the computed
        winding sum subtracts $@$. The omitted windings and the profile correction change
        this difference by less than $@$ in total. This gives $E(0,0)\simeq@$""",
        round(tree, 10), round(cas, 10), 4.4e-9, sig(tree-cas))


def compare_reports(tex, reports):
    compare_barrier_tables(tex, reports)
    paper = Paper(tex)
    compare_scales(paper, reports["physical_scales.py"])
    compare_flux(paper, reports["check_flux_steps.py"])
    compare_trial(paper, reports["code/check.py"])
    print("Body scales, neighboring flux energies and starting energy match the fresh calculations.")
