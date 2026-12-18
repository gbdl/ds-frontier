module

public import OM5.Homogeneous
public import OM5.MetricChart

/-! # Bounds for the Wilson comparison chart

Absorb the prefactor X²Y²Z into a common length rescaling of the elevenfold
inverse winding length. All remaining variations are linear in the cylinder
coordinates before exponentiation. The dominant winding has |j_t−5j_s/6|=1/12.
-/
@[expose] public section
namespace OM5.Homogeneous.Cylinder
open MetricChart
noncomputable section

def lengths (c : ℝ) (t : Fin 9 → ℝ) : Lengths :=
  let l := MetricChart.lengths c t
  ⟨l 0, l 1, l 2, l 3, l 4, l 5, l 6⟩

def shears (c : ℝ) (t : Fin 9 → ℝ) : Shears :=
  let d := MetricChart.shears c t
  ⟨d 0, d 1, d 2⟩

theorem positive_lengths (c : ℝ) (t : Fin 9 → ℝ) : (lengths c t).Positive := by
  constructor <;> simp [lengths, MetricChart.lengths, referenceLengths] <;> positivity

def eval (c : ℝ) (t : Fin 9 → ℝ) : (Fin 10 → ℝ) →ₗ[ℝ] ℝ where
  toFun a := a 0 * c + ∑ i, a i.succ * t i
  map_add' a b := by simp [add_mul, Finset.sum_add_distrib]; ring
  map_smul' r a := by simp [mul_assoc, ← Finset.mul_sum, mul_add]

private theorem eval_basis (c : ℝ) (t : Fin 9 → ℝ) (i : Fin 10) :
    eval c t (basis i) = MetricChart.displacement c t i := rfl

def prefRow : Fin 10 → ℝ := (2 : ℝ) • basis 0 + (2 : ℝ) • basis 1 + basis 6

def scale (c : ℝ) (t : Fin 9 → ℝ) : ℝ := (eval c t prefRow) / 11

def adjustedRow (i : Fin 5) : Fin 10 → ℝ := basis ((i.natAdd 2).castLE (by decide)) - (1/11 : ℝ) • prefRow
def adjustedLog (c : ℝ) (t : Fin 9 → ℝ) (i : Fin 5) : ℝ := eval c t (adjustedRow i)

theorem adjustedLog_eq (c : ℝ) (t : Fin 9 → ℝ) (i : Fin 5) :
    adjustedLog c t i = MetricChart.displacement c t ((i.natAdd 2).castLE (by decide)) - scale c t := by
  simp only [adjustedLog, adjustedRow, map_sub, map_smul, smul_eq_mul, scale]
  rw [eval_basis]
  ring

theorem prefactor_log (c : ℝ) (t : Fin 9 → ℝ) : 11 * scale c t =
    2 * MetricChart.displacement c t 0 + 2 * MetricChart.displacement c t 1 +
      MetricChart.displacement c t 6 := by
  simp only [scale, prefRow, map_add, map_smul, smul_eq_mul]
  simp only [eval_basis]
  ring

def low (a : Fin 10 → ℝ) : ℝ :=
  min (a 0 * (-0.13)) (a 0 * 0.18) - 0.05 * ∑ j : Fin 9, |a j.succ|

theorem lower {c : ℝ} {t : Fin 9 → ℝ} (h : InCylinder c t) (a : Fin 10 → ℝ) :
    low a ≤ eval c t a := by
  have ht (i : Fin 9) : |t i| ≤ 0.05 := by
    have hi : t i ^ 2 ≤ ∑ j, t j ^ 2 :=
      Finset.single_le_sum (f := fun j => t j ^ 2) (fun j _ => sq_nonneg _) (Finset.mem_univ i)
    rw [abs_le]
    constructor <;> nlinarith [h.2.2]
  have hs : ∑ j : Fin 9, -(|a j.succ| * 0.05) ≤ ∑ j : Fin 9, a j.succ * t j :=
    Finset.sum_le_sum fun j _ => by
      have hh := mul_le_mul_of_nonneg_left (ht j) (abs_nonneg (a j.succ))
      rw [← abs_mul] at hh
      exact (abs_le.mp hh).1
  have hc : min (a 0 * (-0.13)) (a 0 * 0.18) ≤ a 0 * c := by
    rcases le_total 0 (a 0) with ha | ha
    · exact (min_le_left _ _).trans (mul_le_mul_of_nonneg_left h.1 ha)
    · exact (min_le_right _ _).trans (mul_le_mul_of_nonpos_left h.2.1 ha)
  simp only [Finset.sum_neg_distrib, ← Finset.sum_mul] at hs
  unfold low eval
  dsimp
  linarith

/-- The reference squared lengths of the orbit that accounts for most of the sum. -/
def leadingSquares : Fin 5 → ℝ := ![(185.290139/2)^2,(122.606849/2)^2,
  (1243.45366/12)^2,(93.222734/2)^2,(196.476972/2)^2]

def leadingRow : Fin 10 → ℝ := ∑ i : Fin 5, leadingSquares i • adjustedRow i

theorem adjustedLog_lower {c : ℝ} {t : Fin 9 → ℝ} (h : InCylinder c t) (i : Fin 5) :
    -0.081 ≤ adjustedLog c t i := by
  apply le_trans _ (lower h (adjustedRow i))
  fin_cases i <;> norm_num [low, adjustedRow, prefRow, basis, numerator, Fin.sum_univ_succ]

theorem leading_log_lower {c : ℝ} {t : Fin 9 → ℝ} (h : InCylinder c t) :
    -0.0095 * (∑ i, leadingSquares i) ≤ ∑ i, leadingSquares i * adjustedLog c t i := by
  have hex : eval c t leadingRow = ∑ i, leadingSquares i * adjustedLog c t i := by
    simp only [leadingRow, map_sum, map_smul, smul_eq_mul, adjustedLog]
  rw [← hex]
  apply le_trans _ (lower h leadingRow)
  norm_num [low, leadingRow, leadingSquares, adjustedRow, prefRow, basis, numerator,
    Fin.sum_univ_succ]

theorem shear_bounds {c : ℝ} {t : Fin 9 → ℝ} (h : InCylinder c t) :
    |(shears c t).dw| ≤ 0.0025 ∧ |(shears c t).dx| ≤ 0.003 ∧ |(shears c t).dy| ≤ 0.003 := by
  have hbound (i : Fin 3) (cap : ℝ)
      (hlo : -cap - referenceShears i ≤ low (basis (i.natAdd 7)))
      (hhi : referenceShears i - cap ≤ low (-basis (i.natAdd 7))) :
      |MetricChart.shears c t i| ≤ cap := by
    have lo := (hlo.trans (lower h _))
    have hi := (hhi.trans (lower h _))
    rw [map_neg] at hi
    change |referenceShears i + eval c t (basis (i.natAdd 7))| ≤ cap
    rw [abs_le]; constructor <;> linarith
  refine ⟨hbound 2 _ ?_ ?_, hbound 0 _ ?_ ?_, hbound 1 _ ?_ ?_⟩ <;>
    norm_num [referenceShears, low, basis, numerator, Fin.sum_univ_succ]

/-- The area criterion required for the sign of the induced bulk contribution
at fixed metric throughout the ten-dimensional cylinder. -/
theorem flux_area {c : ℝ} {t : Fin 9 → ℝ} (h : InCylinder c t) :
    (shears c t).dx * (shears c t).dy ≤
      79966 * (lengths c t).U * (lengths c t).V / (8 * (lengths c t).X * (lengths c t).Y) := by
  let a := basis 2 + basis 3 - basis 0 - basis 1
  have hlog : -0.5 ≤ eval c t a := by
    apply le_trans _ (lower h a)
    norm_num [a, low, basis, numerator, Fin.sum_univ_succ]
  have he : 0.5 ≤ Real.exp (eval c t a) := by linarith [Real.add_one_le_exp (eval c t a)]
  have hsd := shear_bounds h
  have hsmall := mul_le_mul hsd.2.1 hsd.2.2 (abs_nonneg _) (by norm_num : (0 : ℝ) ≤ 0.003)
  rw [← abs_mul] at hsmall
  apply (le_abs_self _).trans (hsmall.trans _)
  have hr : 79966 * (lengths c t).U * (lengths c t).V /
      (8 * (lengths c t).X * (lengths c t).Y) =
      (79966 * 185.290139 * 122.606849 / (8 * 1681871 * 8275.79)) * Real.exp (eval c t a) := by
    simp only [a, map_sub, map_add, Real.exp_sub, Real.exp_add]
    simp [lengths, MetricChart.lengths, referenceLengths, eval, MetricChart.displacement]
    ring
  rw [hr]
  linarith

end
end OM5.Homogeneous.Cylinder
