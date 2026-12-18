module

public import OM5.MatchedProfile
public import Mathlib.Analysis.Fourier.AddCircleMulti
public import Mathlib.Analysis.Complex.ExponentialBounds

/-! The radius-16 source on the doubled five-torus. The flat reference measure
has unit mass. The shear parameters c and d are 3α and 3β in the paper. -/
@[expose] public noncomputable section
namespace OM5.MatchedSource
open Homogeneous MetricChart MeasureTheory Set
open scoped ENNReal

abbrev Space := UnitAddTorus (Fin 5)
abbrev Mode := Fin 5 → ℤ
abbrev Cover := Fin 5 → ℝ
abbrev Labels := Fin 5 → Bool
local instance : MeasureSpace UnitAddCircle := ⟨AddCircle.haarAddCircle⟩
local instance : IsProbabilityMeasure (volume : Measure UnitAddCircle) :=
  inferInstanceAs (IsProbabilityMeasure AddCircle.haarAddCircle)
local instance : Measure.IsAddHaarMeasure (volume : Measure UnitAddCircle) :=
  inferInstanceAs (Measure.IsAddHaarMeasure AddCircle.haarAddCircle)

def coordShearX (L : Lengths) (s : Shears) := 1/2 + L.X / L.U * s.dx
def coordShearY (L : Lengths) (s : Shears) := 1/2 - L.Y / L.V * s.dy

def distanceSq (L : Lengths) (c d : ℝ) (x : Cover) : ℝ :=
  (L.X * x 0)^2 + (L.Y * x 1)^2 + (L.U * (x 2 + c * x 0))^2 +
  (L.V * (x 3 - d * x 1))^2 + (L.Z * x 4)^2

def project (x : Cover) : Space := fun i => (x i : UnitAddCircle)

def sourceBall (L : Lengths) (c d : ℝ) : Set Space :=
  project '' {x | distanceSq L c d x < 16^2}

theorem sourceBall_open (L : Lengths) (c d : ℝ) : IsOpen (sourceBall L c d) := by
  have ho : IsOpenMap project := IsOpenMap.piMap
    (fun _ : Fin 5 => QuotientAddGroup.isOpenMap_coe)
    (Filter.Eventually.of_forall fun _ => QuotientAddGroup.mk_surjective)
  apply ho
  apply isOpen_lt _ continuous_const
  unfold distanceSq
  fun_prop

theorem sourceBall_mass_pos (L : Lengths) (c d : ℝ) :
    0 < volume.real (sourceBall L c d) := by
  apply ENNReal.toReal_pos
  · apply (sourceBall_open L c d).measure_ne_zero volume
    exact ⟨project 0, 0, by norm_num [distanceSq], rfl⟩
  · exact (measure_lt_top _ _).ne

def center (b : Labels) : Space := fun i =>
  ((if b i then (1/4 : ℝ) else -(1/4 : ℝ)) : UnitAddCircle)

def singleBall (L : Lengths) (c d : ℝ) : Space → ℝ :=
  (sourceBall L c d).indicator (fun _ => (volume.real (sourceBall L c d))⁻¹)

def density (L : Lengths) (c d : ℝ) (x : Space) : ℝ :=
  (∑ b : Labels, singleBall L c d (x - center b)) / 32

theorem singleBall_measurable (L : Lengths) (c d : ℝ) :
    Measurable (singleBall L c d) :=
  measurable_const.indicator (sourceBall_open L c d).measurableSet

theorem singleBall_bounds (L : Lengths) (c d : ℝ) (x : Space) :
    0 ≤ singleBall L c d x ∧ singleBall L c d x ≤ (volume.real (sourceBall L c d))⁻¹ := by
  by_cases h : x ∈ sourceBall L c d <;> simp [singleBall, h, (inv_pos.mpr (sourceBall_mass_pos L c d)).le]

theorem density_bounds (L : Lengths) (c d : ℝ) (x : Space) :
    0 ≤ density L c d x ∧ density L c d x ≤ (volume.real (sourceBall L c d))⁻¹ := by
  have hc : Fintype.card Labels = 32 := by decide
  constructor
  · exact div_nonneg (Finset.sum_nonneg fun _ _ => (singleBall_bounds ..).1) (by norm_num)
  · apply (div_le_iff₀ (by norm_num : (0:ℝ) < 32)).mpr
    calc
      _ ≤ ∑ _ : Labels, (volume.real (sourceBall L c d))⁻¹ :=
        Finset.sum_le_sum fun _ _ => (singleBall_bounds ..).2
      _ = _ := by simp [hc]; ring

theorem density_measurable (L : Lengths) (c d : ℝ) : Measurable (density L c d) := by
  unfold density
  apply Measurable.div_const
  apply Finset.measurable_fun_sum
  intro i _
  exact (singleBall_measurable L c d).comp (measurable_id.sub measurable_const)

theorem total_charge (L : Lengths) (c d : ℝ) : ∫ x, density L c d x = 1 := by
  have hB := (sourceBall_open L c d).measurableSet
  have hi : Integrable (singleBall L c d) :=
    (integrable_const _).indicator hB
  have hshift (b : Labels) : Integrable (fun x => singleBall L c d (x - center b)) := by
    simpa only [sub_eq_add_neg, Function.comp_def] using
      (measurePreserving_add_right (volume : Measure Space) (-center b)).integrable_comp_of_integrable hi
  have hs : ∫ x, singleBall L c d x = 1 := by
    rw [singleBall, integral_indicator hB, setIntegral_const]
    simp [smul_eq_mul, (sourceBall_mass_pos L c d).ne']
  have hc : Fintype.card Labels = 32 := by decide
  unfold density
  rw [integral_div, integral_finsetSum _ (fun b _ => hshift b)]
  simp only [
    sub_eq_add_neg, integral_add_right_eq_self, hs, Finset.sum_const, Finset.card_univ, hc]
  norm_num

/-- Positive eigenvalue of minus the transverse scalar Laplacian. -/
def symbol (L : Lengths) (c d : ℝ) (n : Mode) : ℝ := (2*Real.pi)^2 *
  (((n 0 - c * n 2) / L.X)^2 + ((n 1 + d * n 3) / L.Y)^2 +
    (n 2 / L.U)^2 + (n 3 / L.V)^2 + (n 4 / L.Z)^2)

private theorem int_one {z : ℤ} (hz : z ≠ 0) : 1 ≤ |(z : ℝ)| := by
  exact_mod_cast (Int.one_le_abs hz)

private theorem sq_pitch {z : ℤ} (hz : z ≠ 0) {a b : ℝ} (ha : 0 < a) (hab : a ≤ b) :
    (1 / b)^2 ≤ ((z : ℝ) / a)^2 := by
  rw [← sq_abs ((z : ℝ)/a), abs_div, abs_of_pos ha]
  apply pow_le_pow_left₀ (one_div_nonneg.mpr (ha.le.trans hab))
  exact (div_le_div_of_nonneg_left (by norm_num) ha hab).trans
    (div_le_div_of_nonneg_right (int_one hz) ha.le)

/-- Uniform ordering of the covering periods needed for the momentum gaps. -/
theorem ordered_lengths {u : ℝ} {t : Fin 9 → ℝ} (h : InCylinder u t) :
    let L := Cylinder.lengths u t
    L.Y ≤ L.X ∧ L.U ≤ L.Y ∧ L.V ≤ L.Y ∧ L.Z ≤ L.Y := by
  have cmp (i j : Fin 7) (hlog : -1 ≤ Cylinder.low (basis (j.castLE (by decide)) - basis (i.castLE (by decide))))
      (href : 3 * referenceLengths i ≤ referenceLengths j) :
      MetricChart.lengths u t i ≤ MetricChart.lengths u t j := by
    have hb := (hlog.trans (Cylinder.lower h _))
    rw [map_sub] at hb
    change -1 ≤ displacement u t (j.castLE _) - displacement u t (i.castLE _) at hb
    have he := Real.exp_le_exp.mpr (show displacement u t (i.castLE _) ≤
      1 + displacement u t (j.castLE _) by linarith)
    rw [Real.exp_add] at he
    have hpos : 0 ≤ referenceLengths i := by fin_cases i <;> norm_num [referenceLengths]
    unfold MetricChart.lengths
    calc
      _ ≤ _ := mul_le_mul_of_nonneg_left he hpos
      _ ≤ (3 * referenceLengths i) * Real.exp (displacement u t (j.castLE _)) := by
        rw [← mul_assoc, mul_comm (referenceLengths i)]
        gcongr
        exact Real.exp_one_lt_three.le
      _ ≤ _ := mul_le_mul_of_nonneg_right href (Real.exp_pos _).le
  refine ⟨cmp 1 0 ?_ ?_, cmp 2 1 ?_ ?_, cmp 3 1 ?_ ?_, cmp 6 1 ?_ ?_⟩ <;>
    norm_num [Cylinder.low, referenceLengths, basis, numerator, Fin.sum_univ_succ]

theorem scalar_gap {u : ℝ} {t : Fin 9 → ℝ} (h : InCylinder u t) (c d : ℝ)
    {n : Mode} (hn : n ≠ 0) :
    (MatchedProfile.momentum (Cylinder.lengths u t))^2 ≤ symbol (Cylinder.lengths u t) c d n := by
  let L := Cylinder.lengths u t
  have hp := Cylinder.positive_lengths u t
  obtain ⟨hy,hu,hv,hz⟩ := ordered_lengths h
  change (2*Real.pi/L.X)^2 ≤ _
  rw [div_eq_mul_one_div (2*Real.pi), mul_pow]
  apply mul_le_mul_of_nonneg_left _ (sq_nonneg _)
  by_cases su : n 2 = 0
  · by_cases sv : n 3 = 0
    · by_cases sz : n 4 = 0
      · by_cases sy : n 1 = 0
        · have sx : n 0 ≠ 0 := by
            intro sx
            exact hn (by funext i; fin_cases i <;> simp_all)
          simpa [su,sv,sz,sy] using sq_pitch sx hp.x (le_refl L.X)
        · simp only [su,sv,Int.cast_zero,mul_zero,add_zero,sub_zero]
          linarith [sq_pitch sy hp.y hy, sq_nonneg ((n 0 : ℝ)/L.X), sq_nonneg ((0:ℝ)/L.U),
            sq_nonneg ((0:ℝ)/L.V), sq_nonneg ((n 4 : ℝ)/L.Z)]
      · nlinarith only [sq_pitch sz hp.z (hz.trans hy),
          sq_nonneg (((n 0:ℝ)-c*n 2)/L.X), sq_nonneg (((n 1:ℝ)+d*n 3)/L.Y),
          sq_nonneg ((n 2:ℝ)/L.U), sq_nonneg ((n 3:ℝ)/L.V)]
    · nlinarith only [sq_pitch sv hp.v (hv.trans hy),
        sq_nonneg (((n 0:ℝ)-c*n 2)/L.X), sq_nonneg (((n 1:ℝ)+d*n 3)/L.Y),
        sq_nonneg ((n 2:ℝ)/L.U), sq_nonneg ((n 4:ℝ)/L.Z)]
  · nlinarith only [sq_pitch su hp.u (hu.trans hy),
      sq_nonneg (((n 0:ℝ)-c*n 2)/L.X), sq_nonneg (((n 1:ℝ)+d*n 3)/L.Y),
      sq_nonneg ((n 3:ℝ)/L.V), sq_nonneg ((n 4:ℝ)/L.Z)]


/-- Reflection in the HW wall of the periodic cover. -/
def reflectZ {A : Type*} [Neg A] (x : Fin 5 → A) : Fin 5 → A :=
  fun i => if i = 4 then -x i else x i

private theorem reflected_ball (L : Lengths) (c d : ℝ) (x : Space) :
    reflectZ x ∈ sourceBall L c d ↔ x ∈ sourceBall L c d := by
  have f (y : Space) (h : y ∈ sourceBall L c d) : reflectZ y ∈ sourceBall L c d := by
    obtain ⟨v,hv,rfl⟩ := h
    refine ⟨reflectZ v, ?_, ?_⟩
    · change distanceSq L c d (reflectZ v) < 16^2
      simpa [distanceSq, reflectZ] using hv
    · funext i
      by_cases hi : i = 4 <;> simp [reflectZ,project,hi, QuotientAddGroup.mk_neg]
  constructor
  · intro h
    have hh : reflectZ (reflectZ x) = x := by
      funext i; by_cases hi : i = 4 <;> simp [reflectZ,hi]
    simpa only [hh] using f _ h
  · exact f x

private def flipLabel : Labels ≃ Labels where
  toFun b i := if i = 4 then !(b i) else b i
  invFun b i := if i = 4 then !(b i) else b i
  left_inv b := by funext i; by_cases h : i = 4 <;> simp [h]
  right_inv b := by funext i; by_cases h : i = 4 <;> simp [h]

theorem wall_reflection (L : Lengths) (c d : ℝ) (x : Space) :
    density L c d (reflectZ x) = density L c d x := by
  have hc (b : Labels) : center (flipLabel b) = reflectZ (center b) := by
    funext i
    by_cases hi : i = 4
    · subst i
      cases hv : b 4 <;> simp [center, reflectZ, flipLabel, hv]
    · simp [center, reflectZ, flipLabel, hi]
  have hr (b : Labels) : reflectZ x - center (flipLabel b) = reflectZ (x - center b) := by
    rw [hc]; funext i; by_cases hi : i = 4 <;> simp [reflectZ,hi,sub_eq_add_neg,add_comm]
  unfold density
  congr 1
  rw [← Equiv.sum_comp flipLabel (fun b => singleBall L c d (reflectZ x - center b))]
  apply Finset.sum_congr rfl
  intro b _
  rw [hr]
  by_cases hb : x - center b ∈ sourceBall L c d
  · simp [singleBall,hb,(reflected_ball ..).mpr hb]
  · simp [singleBall,hb,mt (reflected_ball ..).mp hb]

/-- In the source array all five integers are even. If one of the four
transverse integers is nonzero, its eigenvalue exceeds the even y pitch. -/
theorem transverse_gap {u : ℝ} {t : Fin 9 → ℝ} (h : InCylinder u t) (c d : ℝ)
    (n : Mode) (hn : n 1 ≠ 0 ∨ n 2 ≠ 0 ∨ n 3 ≠ 0 ∨ n 4 ≠ 0) :
    (4*Real.pi/(Cylinder.lengths u t).Y)^2 ≤
      symbol (Cylinder.lengths u t) c d (fun i => 2 * n i) := by
  let L := Cylinder.lengths u t
  have hp := Cylinder.positive_lengths u t
  obtain ⟨_,hu,hv,hz⟩ := ordered_lengths h
  have base : (1/L.Y)^2 ≤ (((n 0:ℝ)-c*n 2)/L.X)^2 + (((n 1:ℝ)+d*n 3)/L.Y)^2 +
      ((n 2:ℝ)/L.U)^2 + ((n 3:ℝ)/L.V)^2 + ((n 4:ℝ)/L.Z)^2 := by
    have p₀ := sq_nonneg (((n 0:ℝ)-c*n 2)/L.X)
    have p₁ := sq_nonneg (((n 1:ℝ)+d*n 3)/L.Y)
    have p₂ := sq_nonneg ((n 2:ℝ)/L.U)
    have p₃ := sq_nonneg ((n 3:ℝ)/L.V)
    have p₄ := sq_nonneg ((n 4:ℝ)/L.Z)
    by_cases s : n 3 = 0
    · rcases hn with h₁|h₂|h₃|h₄
      · simp only [s, Int.cast_zero, mul_zero, add_zero] at *
        linarith only [sq_pitch h₁ hp.y (le_refl L.Y), p₀,p₂,p₃,p₄]
      · linarith only [sq_pitch h₂ hp.u hu,p₀,p₁,p₃,p₄]
      · contradiction
      · linarith only [sq_pitch h₄ hp.z hz,p₀,p₁,p₂,p₃]
    · linarith only [sq_pitch s hp.v hv,p₀,p₁,p₂,p₄]
  change (4*Real.pi/L.Y)^2 ≤ symbol L c d _
  simp only [symbol, Int.cast_mul, Int.cast_ofNat]
  convert mul_le_mul_of_nonneg_left base (sq_nonneg (4*Real.pi)) using 1 <;> ring

/-- The complex L² representation of the unit-mass real source. -/
def sourceLp (L : Lengths) (c d : ℝ) : Lp ℂ 2 (volume : Measure Space) :=
  (MemLp.of_bound (Complex.continuous_ofReal.measurable.comp
      (density_measurable L c d)).aestronglyMeasurable
    (volume.real (sourceBall L c d))⁻¹ (Filter.Eventually.of_forall fun x => by
      simpa [Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg (density_bounds L c d x).1]
        using (density_bounds L c d x).2)).toLp _

/-- Zero-mode subtraction and the spectral inverse on the orthogonal complement. -/
def poissonCoeff (L : Lengths) (c d : ℝ) (n : Mode) : ℂ :=
  if n = 0 then 0 else -(MatchedProfile.source L : ℂ) *
    UnitAddTorus.mFourierBasis.repr (sourceLp L c d) n / symbol L c d n

theorem poisson_mem {u : ℝ} {t : Fin 9 → ℝ} (h : InCylinder u t) (c d : ℝ) :
    Memℓp (poissonCoeff (Cylinder.lengths u t) c d) 2 := by
  let L := Cylinder.lengths u t
  let k := MatchedProfile.momentum L
  have hx := (Cylinder.positive_lengths u t).x
  have hk : 0 < k := div_pos (by positivity) hx
  let coeff := UnitAddTorus.mFourierBasis.repr (sourceLp L c d)
  let scale := |MatchedProfile.source L| / k^2
  have hsc : 0 ≤ scale := div_nonneg (abs_nonneg _) (sq_nonneg _)
  apply (coeff.prop.norm.const_smul scale).mono
  intro n
  change ‖poissonCoeff L c d n‖ ≤ scale * ‖coeff n‖
  by_cases hn : n = 0
  · simpa [poissonCoeff,hn] using mul_nonneg hsc (norm_nonneg (coeff 0))
  · have hEig := scalar_gap h c d hn
    change k^2 ≤ symbol L c d n at hEig
    have hpos := lt_of_lt_of_le (sq_pos_of_pos hk) hEig
    simp only [poissonCoeff,hn,↓reduceIte,norm_div,norm_mul,norm_neg,Complex.norm_real,
      Real.norm_eq_abs,abs_of_pos hpos]
    change |MatchedProfile.source L| * ‖coeff n‖ / symbol L c d n ≤ _
    rw [div_mul_eq_mul_div]
    exact div_le_div_of_nonneg_left (mul_nonneg (abs_nonneg _) (norm_nonneg _))
      (sq_pos_of_pos hk) hEig

def field {u : ℝ} {t : Fin 9 → ℝ} (h : InCylinder u t) (c d : ℝ) :
    Lp ℂ 2 (volume : Measure Space) :=
  UnitAddTorus.mFourierBasis.repr.symm ⟨_, poisson_mem h c d⟩

theorem field_coeff {u : ℝ} {t : Fin 9 → ℝ} (h : InCylinder u t) (c d : ℝ) (n : Mode) :
    UnitAddTorus.mFourierCoeff (field h c d) n = poissonCoeff (Cylinder.lengths u t) c d n := by
  rw [← UnitAddTorus.mFourierBasis_repr,field,LinearIsometryEquiv.apply_symm_apply]

theorem field_mean {u : ℝ} {t : Fin 9 → ℝ} (h : InCylinder u t) (c d : ℝ) :
    ∫ x, field h c d x = 0 := by
  simpa [UnitAddTorus.mFourierCoeff, UnitAddTorus.mFourier_zero,poissonCoeff] using
    field_coeff h c d 0

/-- The distributional Poisson equation tested on each Fourier character.
Finite linear combinations give all trigonometric-polynomial tests. -/
theorem poisson_weak_mode {u : ℝ} {t : Fin 9 → ℝ} (h : InCylinder u t) (c d : ℝ) (n : Mode) :
    let L := Cylinder.lengths u t
    (-(symbol L c d n : ℂ)) * UnitAddTorus.mFourierCoeff (field h c d) n =
      if n = 0 then 0 else (MatchedProfile.source L : ℂ) *
        UnitAddTorus.mFourierCoeff (sourceLp L c d) n := by
  let L := Cylinder.lengths u t
  change (-(symbol L c d n : ℂ)) * _ = _
  rw [field_coeff]
  by_cases hn : n = 0
  · simp [poissonCoeff, hn]
  · have hx := (Cylinder.positive_lengths u t).x
    have hk : 0 < MatchedProfile.momentum L := div_pos (by positivity) hx
    have hEig : 0 < symbol L c d n := (sq_pos_of_pos hk).trans_le (scalar_gap h c d hn)
    simp only [poissonCoeff,hn,↓reduceIte,UnitAddTorus.mFourierBasis_repr]
    change (-(symbol L c d n : ℂ)) * (_ / (symbol L c d n : ℂ)) = _
    field_simp [hEig.ne']

end OM5.MatchedSource
