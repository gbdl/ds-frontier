module

public import OM5.HomogeneousCylinder
public import OM5.Overlap
public import Mathlib.Analysis.Real.Pi.Bounds
public import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.Periodic
public import Mathlib.Analysis.Convex.Integral
public import Mathlib.Analysis.Convex.Mul

/-! # Long-direction Poisson profile and source scale

In Planck units, averaging the two source slices along the four shorter
directions gives the printed unsmoothed parabola on one half-period.
The overall Poisson strength and the comparison momentum use the physical
lengths of the full metric cylinder. -/

@[expose] public noncomputable section

namespace OM5.MatchedProfile

open Homogeneous MetricChart Set MeasureTheory

def source (L : Lengths) := 32 * charge / (L.X * L.Y * L.U * L.V * L.Z)
def momentum (L : Lengths) := 2 * Real.pi / L.X
def amplitude (L : Lengths) := 32 * charge * L.X / (L.Y * L.U * L.V * L.Z)
def wave (C ξ : ℝ) := C * (1/96 - ξ^2/2)

private def row := basis 0 - basis 1 - basis 2 - basis 3 - basis 6

private theorem scaling (u : ℝ) (t : Fin 9 → ℝ) :
    amplitude (Cylinder.lengths u t) = amplitude witnessLengths * Real.exp (Cylinder.eval u t row) := by
  simp only [amplitude, row, map_sub, Real.exp_sub]
  simp [Cylinder.lengths, MetricChart.lengths, referenceLengths, Cylinder.eval, displacement,
    witnessLengths, div_eq_mul_inv, mul_inv_rev]
  ring

private theorem log_cap {u : ℝ} {t : Fin 9 → ℝ} (h : InCylinder u t) :
    Cylinder.eval u t row ≤ 0.108415 := by
  have head : row 0 = -0.161844768037 := by norm_num [row,basis,numerator]
  have hn : Real.sqrt (∑ i : Fin 9, (row i.succ)^2) ≤ 1.74749 := by
    apply (Real.sqrt_le_iff).mpr
    constructor
    · norm_num
    · norm_num [row,basis,numerator,Fin.sum_univ_succ]
  have ht : Real.sqrt (∑ i, (t i)^2) ≤ 0.05 := (Real.sqrt_le_iff).mpr ⟨by norm_num,by convert h.2.2 using 1; norm_num⟩
  have hsum := (Real.sum_mul_le_sqrt_mul_sqrt Finset.univ (fun i : Fin 9 => row i.succ) t).trans
    (mul_le_mul hn ht (Real.sqrt_nonneg _) (by norm_num))
  change row 0 * u + ∑ i : Fin 9, row i.succ * t i ≤ _
  rw [head]
  linarith only [hsum,h.1]

private theorem witness_bound : amplitude witnessLengths < 0.361406 := by
  have hπ : Real.pi ≤ 3.141593 := Real.pi_lt_d6.le
  have hq : charge ≤ (2 * (3.141593 : ℝ))^3 :=
    pow_le_pow_left₀ (by positivity) (by linarith only [hπ]) _
  norm_num [amplitude,witnessLengths] at ⊢
  linarith only [hq]

/-- The complete mean-field cylinder, including its faces. -/
theorem amplitude_bound {u : ℝ} {t : Fin 9 → ℝ} (h : InCylinder u t) :
    0 < amplitude (Cylinder.lengths u t) ∧ amplitude (Cylinder.lengths u t) < 0.4028 := by
  have expcap : Real.exp (0.108415 : ℝ) ≤ 1.11452 := by
    apply (Real.exp_bound' (n := 5) (by norm_num) (by norm_num) (by decide)).trans
    norm_num [Finset.sum_range_succ, Nat.factorial]
  rw [scaling]
  have hpos : 0 < amplitude witnessLengths := by
    unfold amplitude witnessLengths
    positivity [charge_pos]
  exact ⟨mul_pos hpos (Real.exp_pos _),
    (mul_le_mul witness_bound.le ((Real.exp_le_exp.mpr (log_cap h)).trans expcap)
      (Real.exp_pos _).le (by norm_num)).trans_lt (by norm_num)⟩

/-- Source-to-momentum ratio in the overlap estimate, independent of the
shape used to smooth each plane. This theorem evaluates the ratio at the
specified momentum, without assuming a spectral gap. -/
theorem source_to_momentum {u : ℝ} {t : Fin 9 → ℝ} (h : InCylinder u t) :
    let L := Cylinder.lengths u t
    source L / (momentum L)^2 < (0.10104 : ℝ)^2 := by
  let L := Cylinder.lengths u t
  have hp := Cylinder.positive_lengths u t
  have eqn : source L / (momentum L)^2 = amplitude L / (2 * Real.pi)^2 := by
    unfold source momentum amplitude
    field_simp [show L.X ≠ 0 from hp.x.ne']

  dsimp only
  change source L / (momentum L)^2 < _
  rw [eqn,div_lt_iff₀ (by positivity : 0 < (2 * Real.pi)^2)]
  have hl : 3.141592 ≤ Real.pi := Real.pi_gt_d6.le
  have sq := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 2 * 3.141592)
    (by linarith only [hl] : 2 * 3.141592 ≤ 2 * Real.pi) 2
  exact (amplitude_bound h).2.trans_le (by linarith only [sq])

/-- Mean and mean square of the exact unsmoothed x-mode on a half-period. -/
theorem wave_moments (C : ℝ) :
    2 * (∫ ξ in (-(1/4 : ℝ))..(1/4 : ℝ), wave C ξ) = 0 ∧
    2 * (∫ ξ in (-(1/4 : ℝ))..(1/4 : ℝ), (wave C ξ)^2) = C^2 / 11520 := by
  have d₁ (t : ℝ) : HasDerivAt (fun x : ℝ => C * (x/96 - x^3/6)) (wave C t) t := by
    convert (((hasDerivAt_id t).div_const 96).fun_sub (((hasDerivAt_id t).fun_pow 3).div_const 6)).const_mul C using 1 <;>
      simp [wave]; ring_nf; simp
  have d₂ (t : ℝ) : HasDerivAt (fun x : ℝ => C^2 * (x/9216 - x^3/288 + x^5/20)) ((wave C t)^2) t := by
    convert ((((hasDerivAt_id t).div_const 9216).fun_sub (((hasDerivAt_id t).fun_pow 3).div_const 288)).fun_add
      (((hasDerivAt_id t).fun_pow 5).div_const 20)).const_mul (C^2) using 1 <;>
      simp [wave]; ring_nf
  have hc : Continuous (wave C) := by unfold wave; fun_prop
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => d₁ x) (hc.intervalIntegrable ..),
      intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => d₂ x) ((hc.pow 2).intervalIntegrable ..)]
  constructor <;> ring

theorem wave_rms {u : ℝ} {t : Fin 9 → ℝ} (h : InCylinder u t) :
    let C := amplitude (Cylinder.lengths u t)
    Real.sqrt (2 * (∫ ξ in (-(1/4 : ℝ))..(1/4 : ℝ), (wave C ξ)^2)) < 0.003753 := by
  dsimp only
  rw [(wave_moments _).2]
  apply (Real.sqrt_lt' (by norm_num)).mpr
  have ha := amplitude_bound h
  have hs := pow_le_pow_left₀ ha.1.le ha.2.le 2
  linarith only [hs]

abbrev HalfCircle := AddCircle (1/2 : ℝ)

local instance : Fact (0 < (1/2 : ℝ)) := ⟨by norm_num⟩

def periodicWave (C : ℝ) : HalfCircle → ℝ :=
  AddCircle.liftIoc (1/2 : ℝ) (-(1/4 : ℝ)) (wave C)

/-- Smoothing either source slice with the same translated, positive
unit-mass distribution convolves the long profile with its projected
displacement distribution. Any such convolution obeys the same RMS bound,
including the x projection of a uniform source ball. -/
theorem smoothed_wave_rms {u : ℝ} {t : Fin 9 → ℝ} (h : InCylinder u t)
    (ν : Measure HalfCircle) [IsProbabilityMeasure ν] :
    let C := amplitude (Cylinder.lengths u t)
    Real.sqrt (2 * (∫ x : HalfCircle, (∫ a, periodicWave C (x+a) ∂ν)^2)) < 0.003753 := by
  let C := amplitude (Cylinder.lengths u t)
  let f := periodicWave C
  have hc : Continuous f := AddCircle.liftIoc_continuous (by norm_num [wave])
    (show Continuous (wave C) by unfold wave; fun_prop).continuousOn
  have c2 : Continuous (fun z : HalfCircle × HalfCircle => (f (z.1+z.2))^2) :=
    (hc.comp (continuous_fst.add continuous_snd)).pow 2
  have hint : Integrable (fun z : HalfCircle × HalfCircle => (f (z.1+z.2))^2) (volume.prod ν) :=
    c2.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  have bound (x : HalfCircle) :
      (∫ a, f (x+a) ∂ν)^2 ≤ ∫ a, (f (x+a))^2 ∂ν := by
    have hcont : Continuous (fun a => f (x+a)) := hc.comp (continuous_const.add continuous_id)
    exact (Even.convexOn_pow (𝕜 := ℝ) even_two).map_integral_le
      ((continuous_id.pow 2).continuousOn) isClosed_univ (Filter.Eventually.of_forall fun _ => mem_univ _)
      (hcont.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _))
      ((hcont.pow 2).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _))
  have havg := integral_mono_of_nonneg (Filter.Eventually.of_forall (fun x : HalfCircle => sq_nonneg (∫ a, f (x+a) ∂ν)))
    hint.integral_prod_left (Filter.Eventually.of_forall bound)
  have hswap := integral_integral_swap (f := fun x a => (f (x+a))^2) hint
  have htrans (a : HalfCircle) : (∫ x, (f (x+a))^2) = ∫ x, (f x)^2 :=
    integral_add_right_eq_self (fun x => (f x)^2) a
  simp [htrans, Measure.real] at hswap
  have heq : (∫ x : HalfCircle, (f x)^2) = ∫ ξ in (-(1/4 : ℝ))..(1/4 : ℝ), (wave C ξ)^2 := by
    change (∫ x : HalfCircle, AddCircle.liftIoc _ _ (fun ξ => (wave C ξ)^2) x) = _
    rw [AddCircle.integral_liftIoc_eq_intervalIntegral]
    norm_num
  exact (Real.sqrt_le_sqrt (mul_le_mul_of_nonneg_left (havg.trans_eq (hswap.trans heq)) (by norm_num : (0:ℝ) ≤ 2))).trans_lt
    (wave_rms h)

/-- Orthogonality of the long and transverse Fourier sectors permits adding
their mean squares. Only the long RMS bound is supplied by the theorem above.
The last two radii are inputs for the transverse and Bianchi contributions. -/
theorem matched_rms {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    {long short δ : E} (ho : inner ℝ long short = 0)
    (hl : ‖long‖ ≤ 0.003753) (hs : ‖short‖ ≤ 3.895e-5) (hδ : ‖δ‖ ≤ 3.44e-7) :
    ‖long + short + δ‖ < 0.00376 := by
  have he := norm_add_sq_eq_norm_sq_add_norm_sq_real ho
  have hsq := add_le_add (pow_le_pow_left₀ (norm_nonneg _) hl 2) (pow_le_pow_left₀ (norm_nonneg _) hs 2)
  have hlt : ‖long + short‖ < 0.003754 := by nlinarith only [he,hsq,sq_nonneg (‖long+short‖-0.003754)]
  linarith only [norm_add_le (long+short) δ,hδ,hlt]

/-- The overlap theorem with its source strength and circle momentum now
fixed by the actual cylinder geometry. The Poincaré inequality for the
tested field, oscillation and Bianchi correction remain independent inputs. -/
theorem overlap_on_cylinder {Ω E : Type*} [MeasurableSpace Ω] [NormedAddCommGroup E]
    [InnerProductSpace ℝ E] {μ : Measure Ω} (test : Overlap.PoissonTest μ E)
    {u : ℝ} {t : Fin 9 → ℝ} (h : InCylinder u t)
    (δ : Lp E 2 μ) (ρ : Ω → ℝ) {v : ℝ} (hv : 0 ≤ v)
    (hw : ∀ᵐ x ∂μ, 0 ≤ test.w x ∧ test.w x ≤ v) (hρ : ∀ᵐ x ∂μ, 0 ≤ ρ x)
    (hpoisson : ∀ᵐ x ∂μ, test.lap x = source (Cylinder.lengths u t) * (ρ x - 1))
    (hgap : momentum (Cylinder.lengths u t) * ‖test.ψ‖ ≤ ‖test.gradψ‖)
    (hosc : v ≤ 0.017173) (hδ : ‖δ‖ ≤ 0.000004 * ‖test.gradψ‖) :
    ‖test.overlap + δ‖ ≤ 0.039 * ‖test.gradψ‖ := by
  rcases Cylinder.positive_lengths u t with ⟨hx,hy,hu,hv',_,_,hz⟩
  apply Overlap.matched_overlap test δ ρ hv _ _ hw hρ hpoisson hgap hosc (source_to_momentum h).le hδ
  · unfold source
    positivity [charge_pos]
  · unfold momentum
    positivity

end OM5.MatchedProfile
