module

public import OM5.OverlapPeriodic
public import Mathlib.MeasureTheory.Function.L2Space
public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.NormNum
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Ring

/-! # The warp overlap in the estimate `eq:warp-gradient-estimate`

Use the normalized volume measure for the paper's RMS norms. The abstract argument works
for any measure. `PoissonTest` specifies the weak Green identity for the single test
`(h - min h) ψ²`. `periodic_poisson_test` proves this identity in rectangular covering
coordinates from differentiability and matching opposite faces. Identifying the concrete
regulated fields and their spectral and numerical bounds remains a geometric input.
-/

@[expose] public section

namespace OM5.Overlap

open MeasureTheory
open scoped InnerProductSpace

variable {Ω E : Type*} [MeasurableSpace Ω] [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Input for testing the weak Poisson equation on the periodic cover. `w` is `h - min h`.
The two `Lp` representatives identify the products in the gradient of `w ψ²`. -/
structure PoissonTest (μ : Measure Ω) (E : Type*) [NormedAddCommGroup E] [InnerProductSpace ℝ E] where
  ψ : Lp ℝ 2 μ
  gradψ : Lp E 2 μ
  gradH : Ω → E
  w : Ω → ℝ
  lap : Ω → ℝ
  overlap : Lp E 2 μ
  weightedGrad : Lp E 2 μ
  overlap_ae : ∀ᵐ x ∂μ, overlap x = ψ x • gradH x
  weightedGrad_ae : ∀ᵐ x ∂μ, weightedGrad x = w x • gradψ x
  source_integrable : Integrable (fun x => -(lap x) * w x * (ψ x) ^ 2) μ
  green : (∫ x, ⟪gradH x, (ψ x) ^ 2 • gradH x + (2 * w x * ψ x) • gradψ x⟫_ℝ ∂μ) =
    ∫ x, -(lap x) * w x * (ψ x) ^ 2 ∂μ

variable {μ : Measure Ω} (t : PoissonTest μ E)

/-- Expansion of the Green identity, before bounding either term. -/
theorem test_identity :
    ‖t.overlap‖ ^ 2 + 2 * ⟪t.overlap, t.weightedGrad⟫_ℝ =
      ∫ x, -(t.lap x) * t.w x * (t.ψ x) ^ 2 ∂μ := by
  rw [← t.green, ← real_inner_self_eq_norm_sq t.overlap, L2.inner_def, L2.inner_def,
    ← integral_const_mul, ← integral_add (L2.integrable_inner (𝕜 := ℝ) _ _)
      ((L2.integrable_inner (𝕜 := ℝ) _ _).const_mul 2)]
  apply integral_congr_ae
  filter_upwards [t.overlap_ae, t.weightedGrad_ae] with x hu hw
  simp only [hu, hw, inner_add_right, real_inner_smul_left, real_inner_smul_right]
  ring

/-- The source sign and Cauchy–Schwarz give the inequality `eq:warp-gradient-estimate`. -/
theorem weak_overlap {v c : ℝ} (hc : 0 ≤ c)
    (hw : ∀ᵐ x ∂μ, 0 ≤ t.w x ∧ t.w x ≤ v) (hlap : ∀ᵐ x ∂μ, -c ≤ t.lap x) :
    ‖t.overlap‖ ^ 2 ≤ v * c * ‖t.ψ‖ ^ 2 + 2 * v * ‖t.overlap‖ * ‖t.gradψ‖ := by
  have hweighted : ‖t.weightedGrad‖ ≤ v * ‖t.gradψ‖ := by
    apply Lp.norm_le_mul_norm_of_ae_le_mul
    filter_upwards [t.weightedGrad_ae, hw] with x hprod hx
    rw [hprod, norm_smul, Real.norm_eq_abs, abs_of_nonneg hx.1]
    exact mul_le_mul_of_nonneg_right hx.2 (norm_nonneg _)
  have hsource : (∫ x, -(t.lap x) * t.w x * (t.ψ x) ^ 2 ∂μ) ≤ v * c * ‖t.ψ‖ ^ 2 := by
    rw [← real_inner_self_eq_norm_sq t.ψ, L2.inner_def, ← integral_const_mul]
    apply integral_mono_ae t.source_integrable ((L2.integrable_inner (𝕜 := ℝ) _ _).const_mul _)
    filter_upwards [hw, hlap] with x hx hl
    rw [real_inner_self_eq_norm_sq, Real.norm_eq_abs, sq_abs]
    apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
    calc
      -(t.lap x) * t.w x ≤ c * t.w x := mul_le_mul_of_nonneg_right (by linarith) hx.1
      _ ≤ c * v := mul_le_mul_of_nonneg_left hx.2 hc
      _ = v * c := mul_comm _ _
  have hcross := (neg_le_abs ⟪t.overlap, t.weightedGrad⟫_ℝ).trans
    ((abs_real_inner_le_norm _ _).trans (mul_le_mul_of_nonneg_left hweighted (norm_nonneg _)))
  linarith only [test_identity t, hsource, hcross]

/-- Poincaré from Parseval and a momentum gap on occupied modes. `power i` is the squared
Fourier amplitude. The zero mode may be present in the index set with zero amplitude.
The same statement applies to a finite EFT truncation or a convergent full expansion. -/
theorem fourier_poincare {ι : Type*} (power momentum : ι → ℝ) {k P B : ℝ}
    (hk : 0 ≤ k) (hB : 0 ≤ B) (hpower : ∀ i, 0 ≤ power i)
    (hgap : ∀ i, power i ≠ 0 → k ≤ momentum i)
    (hparseval : HasSum power (P ^ 2))
    (hderivative : HasSum (fun i => (momentum i) ^ 2 * power i) (B ^ 2)) : k * P ≤ B := by
  have hmode (i) : k ^ 2 * power i ≤ (momentum i) ^ 2 * power i := by
    by_cases hz : power i = 0
    · simp [hz]
    have hi := hgap i hz
    apply mul_le_mul_of_nonneg_right _ (hpower i)
    nlinarith only [mul_nonneg (sub_nonneg.mpr hi) (by linarith : 0 ≤ momentum i + k)]
  have hsq := hasSum_le hmode (hparseval.mul_left (k ^ 2)) hderivative
  by_contra! h
  nlinarith only [hsq, mul_self_lt_mul_self hB h]

/-- Solve the quadratic without dividing by the size of the gradient. This includes the
zero-gradient perturbation. `P`, `B`, `A` denote the norms of ψ, ∇ψ, and ψ∇h. -/
theorem quadratic_bound {A B P v c k : ℝ} (hB : 0 ≤ B) (hP : 0 ≤ P) (hv : 0 ≤ v)
    (hc : 0 ≤ c) (hk : 0 < k) (hgap : k * P ≤ B)
    (hquad : A ^ 2 ≤ v * c * P ^ 2 + 2 * v * A * B) :
    A ≤ (v + Real.sqrt (v ^ 2 + v * (c / k ^ 2))) * B := by
  have hP' : P ≤ B / k := (le_div_iff₀ hk).2 (by linarith)
  have hP2 : P ^ 2 ≤ (B / k) ^ 2 := by nlinarith [mul_nonneg (sub_nonneg.mpr hP') (by positivity : 0 ≤ B / k + P)]
  have hs : 0 ≤ v ^ 2 + v * (c / k ^ 2) := by positivity
  have hmul := mul_le_mul_of_nonneg_left hP2 (mul_nonneg hv hc)
  have hdiv : v * c * (B / k) ^ 2 = v * (c / k ^ 2) * B ^ 2 := by
    rw [div_pow]
    simp only [div_eq_mul_inv]
    ring
  have hsq : (A - v * B) ^ 2 ≤ (Real.sqrt (v ^ 2 + v * (c / k ^ 2)) * B) ^ 2 := by
    rw [mul_pow, Real.sq_sqrt hs]
    nlinarith only [hquad, hmul, hdiv]
  by_contra! h
  have hlt : Real.sqrt (v ^ 2 + v * (c / k ^ 2)) * B < A - v * B := by linarith
  have hh := mul_self_lt_mul_self (mul_nonneg (Real.sqrt_nonneg _) hB) hlt
  nlinarith only [hh, hsq]

/-- With the printed radius-16 bounds, the coefficient for the Poisson profile is below 0.03886. -/
theorem coefficient {v q : ℝ} (hv : 0 ≤ v) (hv' : v ≤ 0.017173)
    (hq : q ≤ 0.10104 ^ 2) : v + Real.sqrt (v ^ 2 + v * q) < 0.03886 := by
  have hprod : v * q ≤ 0.017173 * 0.10104 ^ 2 :=
    (mul_le_mul_of_nonneg_left hq hv).trans (mul_le_mul_of_nonneg_right hv' (by norm_num))
  have hsquare : v ^ 2 ≤ 0.017173 ^ 2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hv') (by linarith : 0 ≤ 0.017173 + v)]
  have hroot := Real.sqrt_le_sqrt (add_le_add hsquare hprod)
  have hnum : Real.sqrt ((0.017173 : ℝ) ^ 2 + 0.017173 * 0.10104 ^ 2) < 0.03886 - 0.017173 :=
    (Real.sqrt_lt' (by norm_num)).2 (by norm_num)
  linarith only [hv', hroot, hnum]

/-- The regulated Poisson source on the cover is `c(ρ-1)` with nonnegative density. -/
theorem regulated_source_lower {c : ℝ} {ρ lap : Ω → ℝ} (hc : 0 ≤ c)
    (hρ : ∀ᵐ x ∂μ, 0 ≤ ρ x) (hpoisson : ∀ᵐ x ∂μ, lap x = c * (ρ x - 1)) :
    ∀ᵐ x ∂μ, -c ≤ lap x := by
  filter_upwards [hρ, hpoisson] with x hx h
  rw [h]
  nlinarith only [mul_nonneg hc hx]

/-- The final 0.039 bound on `ψ ∇K_*`, including the Bianchi profile correction `δ`.
The cutoff-dependent bounds on oscillation, source strength, and the correction are explicit. -/
theorem matched_overlap {v c k : ℝ} (δ : Lp E 2 μ) (ρ : Ω → ℝ)
    (hv : 0 ≤ v) (hc : 0 ≤ c) (hk : 0 < k) (hw : ∀ᵐ x ∂μ, 0 ≤ t.w x ∧ t.w x ≤ v)
    (hρ : ∀ᵐ x ∂μ, 0 ≤ ρ x) (hpoisson : ∀ᵐ x ∂μ, t.lap x = c * (ρ x - 1))
    (hgap : k * ‖t.ψ‖ ≤ ‖t.gradψ‖) (hosc : v ≤ 0.017173) (hsource : c / k ^ 2 ≤ 0.10104 ^ 2)
    (hδ : ‖δ‖ ≤ 0.000004 * ‖t.gradψ‖) : ‖t.overlap + δ‖ ≤ 0.039 * ‖t.gradψ‖ := by
  have hlap := regulated_source_lower hc hρ hpoisson
  have h := quadratic_bound (norm_nonneg _) (norm_nonneg _) hv hc hk hgap (weak_overlap t hc hw hlap)
  have hmain := h.trans (mul_le_mul_of_nonneg_right (coefficient hv hosc hsource).le (norm_nonneg _))
  linarith only [norm_add_le t.overlap δ, hmain, hδ, norm_nonneg t.gradψ]

end OM5.Overlap
