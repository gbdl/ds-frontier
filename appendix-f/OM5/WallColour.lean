module

public import Mathlib.Tactic
public import Mathlib.Analysis.Calculus.Deriv.Comp
public import Mathlib.Analysis.Calculus.Deriv.Add

/-! The adjoint colour slots before quotient and gauge projection. We use the
standard even-coordinate realization of E₈, with the magnetic SU(3) simple
roots e₁−e₂ and e₂−e₃. Coordinates for roots below are doubled integers.
Flat E₆ holonomies still act within these charge spaces. -/
@[expose] public section
namespace OM5.WallColour

abbrev Coord := Fin 8 → ℤ

def sign (b : Bool) : ℤ := if b then -1 else 1

def pairRoot (i j : Fin 8) (s t : Bool) : Coord := fun k =>
  (if k = i then 2 * sign s else 0) + (if k = j then 2 * sign t else 0)

def halfRoot (m : Fin 256) : Coord := fun i => sign (m.val.testBit i.val)

def evenMask (m : Fin 256) : Bool := ((List.finRange 8).countP (fun i => m.val.testBit i.val)) % 2 == 0

def pairLabels := ((List.finRange 8).product (List.finRange 8)).filter (fun ij => ij.1 < ij.2)

def pairRoots : List Coord := pairLabels.flatMap fun (i,j) =>
  [pairRoot i j false false, pairRoot i j false true, pairRoot i j true false, pairRoot i j true true]

def halfRoots : List Coord := ((List.finRange 256).filter evenMask).map halfRoot

def roots := pairRoots ++ halfRoots

/-- Exact labels (6 times the V_m charge, 2 times the H_m charge). -/
def charges (a : Coord) : ℤ × ℤ := (a 0 + a 1 - 2*a 2, a 0-a 1)

inductive Sector | neutral | wilsonCharged | magneticCharged
  deriving DecidableEq, Repr

def sector (v h : ℤ) : Sector :=
  if v ≠ 0 then .magneticCharged else if h ≠ 0 then .wilsonCharged else .neutral

def colours : List (ℤ × ℤ) := List.replicate 8 (0,0) ++ roots.map charges

def count (s : Sector) := colours.countP (fun q => sector q.1 q.2 == s)

theorem charge_partition (v h : ℤ) :
    (sector v h = .neutral ↔ v = 0 ∧ h = 0) ∧
    (sector v h = .wilsonCharged ↔ v = 0 ∧ h ≠ 0) ∧
    (sector v h = .magneticCharged ↔ v ≠ 0) := by
  by_cases hv : v = 0 <;> by_cases hh : h = 0 <;> simp [sector,hv,hh]

theorem root_counts : pairRoots.length = 112 ∧ halfRoots.length = 128 ∧ colours.length = 248 := by
  decide +kernel

-- Distinct integer keys imply distinct coordinate vectors, independently of
-- any injectivity property of this base-five encoding outside the list.
private def key (a : Coord) : ℤ := ∑ i, (a i + 2) * 5 ^ i.val

set_option maxRecDepth 8192 in
set_option maxHeartbeats 4000000 in
theorem roots_distinct : roots.Nodup := by
  apply List.Nodup.of_map (f := key)
  decide +kernel

theorem sector_counts : count .neutral = 80 ∧ count .wilsonCharged = 2 ∧
    count .magneticCharged = 166 := by decide +kernel

/-- A charge-conserving energy has zero linear force on a real charged plane
whenever its unbroken symmetry acts by minus identity on that plane. -/
theorem charged_force_zero {f : ℝ → ℝ} {j : ℝ}
    (symm : ∀ s, f (-s) = f s) (hd : HasDerivAt f j 0) : j = 0 := by
  have hm : HasDerivAt (fun t : ℝ => f (-t)) (-j) 0 := by
    have h0 : HasDerivAt f j (-(0:ℝ)) := by simpa using hd
    simpa [Function.comp_def] using HasDerivAt.comp (h := fun t : ℝ => -t) 0 h0 (hasDerivAt_id (0 : ℝ)).neg
  have h := hm.congr_of_eventuallyEq (Filter.Eventually.of_forall fun t => (symm t).symm)
  linarith [h.unique hd]

end OM5.WallColour
