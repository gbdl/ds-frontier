"""Compare the paired manuscript's numerical tables, roundings and well caption with their inputs."""
import argparse
import csv
import math
import re
import sys
from pathlib import Path

import numpy as np

if not __debug__:
    raise SystemExit("Run with assertions enabled")
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here / "section5"))
from paper_values import Paper, compact, number, sig
import check_minimum as model
from force_and_stiffness_inputs import ROWS, LONG_SHORT, TOTAL, CROSS

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--paper", type=Path)
paper = parser.parse_args().paper
if paper is None:
    from fetch_paper import resolve_paper
    paper = resolve_paper(here)
if paper is None or not paper.is_file():
    parser.error("Manuscript unavailable. Supply --paper path/to/main.tex.")
tex = paper.read_text(encoding="utf-8")
doc = Paper(tex)
header = r"""
    &\multicolumn{2}{c}{Long-wave slope}
    &\multicolumn{2}{c}{Short-wave slope}
    &\multicolumn{3}{c}{Quadratic loss}\\
    \cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(l){6-8}
    Contribution & Bulk & Wall & Bulk & Wall & Bulk & Wall & Mixed"""
derivatives = {}
for key, *cells in doc.rows(header):
    assert key not in derivatives, f"Duplicate derivative row {key}"
    derivatives[key] = tuple(map(number, cells))

labels = {"Local HW terms":"Local HW interactions",
          "Local and threshold terms":"Local operators and thresholds",
          "Long-wavelength loops":"Low 4d loop momenta"}
with (here / "section5/EFT-inputs.csv").open() as f:
    records = list(csv.reader(f))[1:]
assert len(records) == len(ROWS) == 8 and {r[0] for r in records} == set(ROWS)
for name, *data in records:
    assert tuple(map(float, data)) == ROWS[name] + LONG_SHORT[name]
    assert derivatives.pop(compact(labels.get(name, name)), None) == ROWS[name][1:], name
np.testing.assert_allclose(derivatives.pop("Combinedestimate"), TOTAL[1:], atol=1e-12, rtol=0)
assert not derivatives, derivatives
print("All 56 Appendix C derivative entries and totals agree with the CSV and Python.")

from check_finite_well import WELL_PPM, EFT_PPM, V_RANGE, H_RANGE

def ppm(*names):
    return tuple(ROWS[name].value_ppm for name in names)

profiles = {
    r"Classical energy beyond the terms retained in $\mathcal V_0$": (.30,),
    "Local HW wall interactions and OM5 tidal response": ppm("Local HW terms", "OM5 tidal response"),
    "Bulk and wall one-loop corrections beyond the leading Casimir term": ppm("Bulk one loop", "Wall one loop"),
    "Higher loops, local operators and thresholds, Einstein normalization and other small terms":
        ppm("Higher loops", "Local and threshold terms", "Normalization and other"),
}
relaxation = {
    "Response of shorter waves": (19.76,),
    "Response of longer waves, including the warp constraint": (27,),
    "Low four-dimensional momentum part of the bulk and wall loops": ppm("Long-wavelength loops"),
    "Including the remaining modes with fibre momentum or wall charge": (1.50,),
}
rows = doc.rows(r"Contribution at fixed mean fields $\phi$ & Estimate (ppm)")
amounts = []
for title, group in [
    ("Corrections on the matched profiles", profiles),
    ("Profile adjustment and corrections evaluated as the fields relax", relaxation),
]:
    assert rows.pop(0) == [compact(r"\multicolumn{2}{@{}l}{\emph{"+title+"}}")], title
    remaining = {compact(k): v for k, v in group.items()}
    for _ in group:
        key, cell = rows.pop(0)
        assert cell.startswith("$") and cell.endswith("$"), (key, cell)
        values = tuple(map(number, cell[1:-1].split("+")))
        assert values == remaining.pop(key, None), (key, values)
        amounts.extend(values)
assert math.ceil(sum(amounts)) == EFT_PPM < WELL_PPM
assert rows == [
    [compact(r"\textbf{Total estimated magnitude, rounded up}"), rf"$\mathbf{{{EFT_PPM}}}$"],
    [compact("Tolerance from the homogeneous well"), f"${WELL_PPM}$"],
], rows
for sign in ("-", "+"):
    doc.read(r"$\mathcal V_0(\phi)"+sign+r"@\times10^{-6}\mathcal D(\phi)$", EFT_PPM)
doc.eq("corrected-vacuum-ranges", r"""
    @\lesssim\frac{V_{\min}}{M_4^4}\lesssim@,
    @\lesssim\frac{H_4}{M_4}\lesssim@.""", *V_RANGE, *H_RANGE)

print("Section 5.5 uses the Table 3 total and the tested V and H ranges", V_RANGE, H_RANGE)
print("Nominal budget, local ppm", sum(amounts), f"< {EFT_PPM} < {WELL_PPM}")
import check_stiffness as stiffness

classical = np.array([[.120, .0044], [.0153, .059]])
bb, aa, ba = CROSS
correction = np.array([[bb, ba], [ba, aa]])
coupling = (classical + correction).round(4)
matrix = r"\begin{pmatrix}@&@\\@&@\end{pmatrix}"
doc.eq("eftlongshort", r"\underbrace{"+matrix+r"}_{\rm classical}+\underbrace{"
       +matrix+r"}_{\rm corrections}="+matrix+".",
       *classical.flat, *correction.round(4).flat, *coupling.flat)

bulk = round(stiffness.BULK - TOTAL.bulk_cost, 3)
wall = stiffness.WALL
warp = round(stiffness.WARP - TOTAL.bulk_cost, 3)
short_inverse = 1.80/.83
bulk_terms = (.20, round(TOTAL.long_bulk_force, 3))
wall_terms = (.07, round(TOTAL.long_wall_force, 3))
trial_bulk, trial_wall = 7., .85
jb = round(sum(bulk_terms) + 2*coupling[0] @ [trial_bulk, trial_wall], 5)
ja = round(sum(wall_terms) + 2*(stiffness.MIX*6.70 + classical[1] @ [trial_bulk, trial_wall]), 5)
doc.eq("eftlongforces", r"""
    \begin{aligned}
    J_B &=@+@+2(@\cdot@+@\cdot@)\simeq@,\\
    J_A &=@+@+2(@\cdot@+@\cdot@+@\cdot@)\simeq@.
    \end{aligned}""",
    *bulk_terms, coupling[0,0], trial_bulk, coupling[0,1], trial_wall, round(jb,4),
    *wall_terms, stiffness.MIX, 6.70, classical[1,0], trial_bulk, classical[1,1], trial_wall, round(ja,4))
sb = round(.20+TOTAL.short_bulk_force, 3)
sa = round(.07+TOTAL.short_wall_force, 3)
for long, short in ((0.,0.),(.001,.003)):
    s = short_inverse * (sb**2+(sa+short)**2)/4
    fall = jb**2/(4*bulk)+(ja+long)**2/(4*wall)
    rise = jb**2/(4*warp)
    print("Short, long fall and rise, extra wall forces", s,fall,rise,long,short)
    assert s < 19.76 and max(fall,rise) < 27
    if long == short == 0:
        # Before the ellipsis the paper truncates the decimal expansion.
        doc.eq("eftshortenergy", r"""
            \frac{{\Lambda_{\rm short}}}{4}\bigl(@^2+@^2\bigr)=@\ldots<@.""",
            sb, sa, math.floor(s*1e4)/1e4, 19.76)
        doc.eq("eftlongenergy", r"""
            \begin{aligned}
            \text{Decrease}&\lesssim\frac{J_B^2}{4(@)}+\frac{J_A^2}{4(@)}\simeq@,\\
            \text{Increase}&\lesssim\frac{J_B^2}{4(@)}\simeq@.
            \end{aligned}""", bulk, wall, round(fall,2), warp, round(rise,2))

v, ck, loss, _ = doc.read(r"""
    $v<@$ and $c/k^2\le(@)^2$ give a bound below $@$.
    The correction from $1+h$ to $K_*$ adds less than $@$ to this coefficient.""",
    .017173, .10104, .03886, .000004)
assert v + math.sqrt(v*v + v*ck*ck) < loss

# Use the same outward bounds as in Stability12 and test the result
# of solving the inequality with the actual printed matrix.
entries = np.array(doc.eq("kk-direct-bounds", r"""
    j=\begin{pmatrix}@\\ @\end{pmatrix},
    M=\begin{pmatrix}@&@\\ @&@\end{pmatrix}.""",
    4.10e-7, 2.36e-5, .979, -.052, -.052, .315))
j, M = entries[:2], entries[2:].reshape(2,2)
shift_caps = doc.eq("coupled-shift-bound", r"""
    r\le M^{-1}j<\begin{pmatrix}@\\ @\end{pmatrix}.""", 4.44e-6, 7.57e-5)
energy_cap, = doc.eq("kk-direct-energy", r"""
    |E_*-E(0,0)|\le \max_{r\ge0}\bigl(j^Tr-\tfrac12 r^TMr\bigr)
    =\tfrac12 j^TM^{-1}j<@.""", 8.94e-10)
assert np.linalg.eigvalsh(M)[0] > 0 and np.all(np.linalg.inv(M) >= 0)

a = np.loadtxt(here / "Stability12/code/scales371.txt")
scale = np.linalg.norm(a[:7,:], axis=1).max()
r = np.linalg.solve(M,j)
assert np.linalg.norm([22.709,5.334,3.542])*1e-6 < j[1]
assert .995*(.35668-.03833-.00093) > M[1,1]
assert np.argmax(np.linalg.norm(a[:7,:], axis=1)) == 0
norm, cap, percent = doc.read(r"""the row for $X$ has the largest norm, $@$ to five decimal
    places, which we round up to $@$. Thus each length changes by less than $@\%$.""",
    round(scale,5), 2.38, .0011)
assert scale <= cap and 100*math.expm1(cap*r[0]) < percent
assert np.all(r < shift_caps), "eq:coupled-shift-bound"
assert np.all(r >= 0) and 0 <= .5*j@r < energy_cap, "eq:kk-direct-energy"
print("Section 5.1 row norm, displacements, absolute energy change in fixed units",scale,r,.5*j@r)

# Same axis and endpoint evaluation as plot_energy_well.py. Only the axis
# uses the auxiliary flux. All energies use the displayed flux tuple.
q = np.r_[np.zeros(7), 1.6234e-7,9.95035e-6,-0.000604075,0.]
axis = np.linalg.eigh(model.hessian(q,model.images(1900/.998),n1=0.,geff=79968)[:10,:10])[1][:,0]
axis *= np.sign(axis[0])
images = model.images(3800.)
def edge(t,sign):
    f = q.copy()
    f[:10] += t*axis
    d = model.casimir(f,images)[0]
    return np.exp(-sum(f[:7]))*(1e6*(model.tree(f).sum()-d)+sign*WELL_PPM*d)
dots = [edge(-.13,-1), edge(.18,-1), edge(0,1)]
print("Metric endpoints, upper trial in fixed ppm", *dots)
assert [round(v) for v in dots] == [2054,1538,1412]
doc.read(r"Left, both dots ($@$ and $@$) exceed the trial line ($@$).",
         *map(round, dots), label="fig:om5well", env="figure", passage=True)
assert min(dots[:2]) > dots[2]
for b in (-.35,.35):
    f = q.copy()
    f[-1] = b
    gain = 1e6*(model.tree(f).sum()-model.tree(q).sum())/model.casimir(q,images)[0]
    print("Wall endpoint, gain in local ppm, residual gain",b,gain,gain-2*WELL_PPM)
    doc.read(r"""at $b=\pm@$ is about $@$ ppm above $b=0$ before corrections.
        Lowering the endpoint by $@$ ppm and raising the trial by $@$ ppm still
        leaves the dot above the line by about $@-@-@=@$ ppm""",
        abs(b), round(gain), WELL_PPM, WELL_PPM, round(gain), WELL_PPM, WELL_PPM, round(gain-2*WELL_PPM),
        label="fig:om5well", env="figure", passage=True)
    assert abs(gain-1005)<1.5
# Same fitted fields on both sides. The Weyl factor cancels in local ppm.
x = model.fit(images)
lengths = model.L_REF*np.exp(x[:7])
X,Y,U,V,F,W,Z = lengths
mass = np.sqrt(np.prod(lengths)/(8*(2*np.pi)**8))
hubble = np.sqrt(model.D_REF*model.value_gradient(x,images)[0]*np.exp(sum(x[:7]))/3)
gamma = -5/6+x[9]*W/F
susy = 2*np.pi*np.hypot(5/F, (-4-5*gamma)/W)
kk = 2*np.pi/X
scales = {compact(key): (sig(value/mass, digits), sig(value, digits)) for key, value, digits in [
    (r"Eleven-dimensional Planck scale $1/\lp$", 1., 2),
    (r"Bulk supersymmetry breaking $M_{\rm SUSY}$", susy, 2),
    ("Lowest nonzero bosonic KK momentum $k_x$", kk, 2),
    ("Hubble scale $H_4$", hubble, 1),
]}
for key, *cells in doc.rows(r"Scale $m$ & $m/M_4$ & $m\lp$"):
    assert tuple(map(number, cells)) == scales.pop(key, None), key
assert not scales, f"Missing scale rows {scales}"

intro = doc.source.split(compact(r"\subsection{Introduction to the mechanism}"), 1)[0]
for quantity, value, count in [
    (r"\Lambda/M_4^2", 3*(hubble/mass)**2, 2),
    ("H_4/M_4", hubble/mass, None),
]:
    values = re.findall(re.escape("$"+quantity+r"\simeq")+r"([^$]+)\$", intro)
    assert count is None or len(values) == count, (quantity, values)
    if count is None and not values:
        print("Skipped optional inline H_4/M_4 in the introduction (checked in the scale table).")
        continue
    assert all(number(v) == sig(value, 1) for v in values), (quantity, values)
print("Abstract and introductory scales agree with the leading solution.")
delta = model.tree(x,geff=model.G_EFF+8).sum()-model.tree(x).sum()
step = 1e6*delta/model.casimir(x,images)[0]
print("g + 8 at the original fit in local ppm", step)
assert abs(step-66)<1

doc.read(r"""allowed step $g\to g+@$ raises the homogeneous potential at the
    original fitted fields by about $@$ ppm of the local Casimir magnitude.""", 8, round(step))
import contextlib
import io
with contextlib.redirect_stdout(io.StringIO()):
    weight, frame = stiffness.run(return_losses=True)
print('Recomputed second variation of P, upper loss',frame)
weight_cap, frame_cap = doc.read(r"""
    At matching radius $16\lp$ it gives losses below $@$ and $@$, respectively.""",
    *(math.ceil(value*1e5)/1e5 for value in (weight, frame)))
assert weight < weight_cap < stiffness.WEIGHT and frame < frame_cap < stiffness.FRAME

b, a = (math.hypot(*row) for row in coupling)
wall_net = round(wall - TOTAL.wall_cost, 3)
mix_net = round(stiffness.MIX + TOTAL.mixing_cost, 3)
B = bulk - short_inverse*b*b
A = wall_net - short_inverse*a*a
mix = mix_net + short_inverse*a*b
doc.eq("eftreducedcosts", r"""
    \begin{aligned}
    \text{Physical bulk}&@-{\Lambda_{\rm short}} a_B^2\simeq@,\\
    \text{Wall}&@-{\Lambda_{\rm short}} a_A^2\simeq@,\\
    \text{Mixing magnitude}&@+{\Lambda_{\rm short}} a_B a_A\simeq@.
    \end{aligned}""", bulk, round(B,4), wall_net, round(A,4), mix_net, round(mix,4))
pb, pa, pm, floor = doc.eq("eftreducedpositive",
    r"@s^2+@r^2-2(@)sr\gtrsim@(s^2+r^2).", .6082, .7076, .1780, .47)
assert 0 < pb <= B and 0 < pa <= A and 0 <= mix <= pm
def lower(x,y,m):
    return (x+y-math.hypot(x-y,2*m))/2
assert 0 < floor < lower(pb,pa,pm) <= lower(B,A,mix)
print("Appendix C least stiffness before and after outward rounding",lower(B,A,mix),lower(pb,pa,pm))

from force_and_stiffness_inputs import check_higher_loops
wall_loops, bulk_loops = check_higher_loops()
# The reflected energy and variation weight are EFT inputs.
energy, = doc.read("reflected bulk propagation contributes about $@$ ppm.", 13)
w, = doc.read("three propagators gives an estimated weight of $@$.", .0147)
doc.read(r"""a slope of order $@(@)\simeq@$, and two give a quadratic coefficient
    of order $@(@)^2/2\simeq@$.""", energy,w,sig(energy*w,2),energy,w,sig(energy*w*w/2,2))
doc.read(r"""total long-wave bulk slope of $@+@=@$ and a loss of stiffness of $@+@=@$""",
    wall_loops[1], bulk_loops[1], ROWS["Higher loops"].long_bulk_force,
    wall_loops[5], bulk_loops[5], ROWS["Higher loops"].bulk_cost)
print("Reflected example, slope and quadratic coefficient",energy*w,format(energy*w**2/2, ".12g"))
print("Higher loops, wall lines plus pure bulk, adopted energy, long bulk force and bulk cost")
print("   ".join(f"{x} + {y} = {x+y}" for i in (0,1,5)
                for x,y in [(wall_loops[i], bulk_loops[i])]))

import check_extra_modes as neutral

doc.eq("eft-packet-floor", r"Q_{\rm short}\geq@G", neutral.SHORT_FLOOR)
u, uv, v, estimate = doc.eq("eft-packet-estimate",
    r"Q_{\rm est}\geq@u^2-@uv+@v^2\geq@G.", .500,.120,.770,.487)
assert lower(u,v,uv/2) > estimate > 0
doc.eq("eft-added-packet-floor", r"\frac{@}{@}u^2+\frac{@}{@}v^2.", .765,1.82,.890,1.64)
doc.eq("eftextendedcost", r"""
    \begin{aligned} Q_{\rm joint}
    &\geq(@-@)X^2-2(@)XY+(@-@)Y^2\\
    &\geq@(X^2+Y^2).\end{aligned}""",
    neutral.ORIGINAL, neutral.CAP[0,0], neutral.CAP[0,1],
    neutral.ADDED, neutral.CAP[1,1], neutral.JOINT)
joint = np.diag([neutral.ORIGINAL, neutral.ADDED]) - neutral.CAP
assert np.linalg.eigvalsh(joint)[0] >= neutral.JOINT > 0
motion = np.linalg.norm(neutral.FORCE)/(2*neutral.JOINT)
doc.eq("eft-joint-motion",
    r"\left\|\frac{d\delta}{d\lambda}\right\|\leq\frac{\sqrt{@^2+@^2}}{2(@)}<@.",
    *neutral.FORCE, neutral.JOINT, math.ceil(motion*100)/100)
doc.eq("eft-joint-radius", "2(@)(@)=@.", neutral.JOINT, neutral.MOTION_RANGE,
    round(2*neutral.JOINT*neutral.MOTION_RANGE,2))
assert motion < neutral.MOTION_RANGE

matched = sum(math.fsum(values) for values in profiles.values())
alternative = matched + (sb*sb+sa*sa)/(4*neutral.SHORT_FLOOR) + 27 + 7 + 1.5
assert alternative < 292 < WELL_PPM
doc.read(r"""varies by less than $@$ parts per million over the entire range
    $@\leq k_{\max}\lp\leq@$.""", 78, .01, .183)
doc.read("gives the total allowance of $@$ ppm. Even using only the $@$ restoring coefficient",
         EFT_PPM, neutral.SHORT_FLOOR)
doc.read("gives a total below $@$ ppm, still within the sufficient allowance of $@$ ppm.",
         292, WELL_PPM)

force_cap = math.ceil(np.linalg.norm(neutral.FORCE)*1000)/1000
motion_cap = math.ceil(motion*100)/100
doc.read(r"""Integrating with $\|\delta(\lambda)\|\leq@\lambda$ gives
    at most $\tfrac12(@)(@)10^{-12}D(\phi)$ in magnitude,
    below $@$ ppm of $D(\phi)$, well within the $@$ ppm allowance.""",
    motion_cap, force_cap, motion_cap, 5e-6, neutral.TABLE_ALLOWANCE_PPM)
assert .5*force_cap*motion_cap*1e-6 < 5e-6
print("PASS manuscript comparisons")
