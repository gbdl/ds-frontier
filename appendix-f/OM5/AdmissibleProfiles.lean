module

public import OM5.Estimates
public import Mathlib.Analysis.Normed.Operator.ContinuousLinearMap
public import Mathlib.Topology.Homeomorph.Defs

/-! Coordinates for constrained fields. On the fixed finite mode lists the
trace, linear Bianchi and period conditions can be stacked into one linear
map T. The required right-hand side may depend nonlinearly on the other
fields, for example via the boundary Chern--Simons form. -/

@[expose] public noncomputable section
namespace OM5.AdmissibleProfiles

variable {A B D : Type*} [TopologicalSpace A]
  [NormedAddCommGroup B] [NormedSpace ℝ B] [NormedAddCommGroup D] [NormedSpace ℝ D]

/-- A continuous lift of the required data accounts for the accompanying
bulk variation of a wall mode. Keeping all of ker T accounts for every
remaining allowed bulk field exactly once. A can include the mean fields. -/
def constrainedChart (T : B →L[ℝ] D) (data : A → D) (lift : A → B)
    (hl : Continuous lift) (he : ∀ a, T (lift a) = data a) :
    (A × T.ker) ≃ₜ {z : A × B // T z.2 = data z.1} := by
  let f (z : A × T.ker) : {z : A × B // T z.2 = data z.1} :=
    ⟨(z.1,lift z.1 + z.2.val), by simp [he]⟩
  let g (z : {z : A × B // T z.2 = data z.1}) : A × T.ker :=
    (z.val.1,⟨z.val.2 - lift z.val.1, by
      change T _ = 0
      rw [map_sub, he, z.property, sub_self]⟩)
  refine ⟨⟨f,g,?_,?_⟩,?_,?_⟩
  · intro z
    refine Prod.ext ?_ ?_
    · rfl
    apply Subtype.ext
    simp [f,g]
  · intro z
    apply Subtype.ext
    refine Prod.ext ?_ ?_
    · rfl
    simp [f,g]
  · apply Continuous.subtype_mk
    exact continuous_fst.prodMk ((hl.comp continuous_fst).add (continuous_subtype_val.comp continuous_snd))
  · apply Continuous.prodMk continuous_subtype_val.fst
    apply Continuous.subtype_mk
    exact continuous_subtype_val.snd.sub (hl.comp continuous_subtype_val.fst)

/-- Use the same warp coordinates when the Einstein functional I varies:
remove the changing constant direction along e. The reference functional J
only labels the modes. Nonzero I(e) and J(e) suffice. -/
def warpChart (I J : B →L[ℝ] ℝ) (e : B) (hi : I e ≠ 0) (hj : J e ≠ 0) :
    J.ker ≃ₜ {u : B // I u = 1} := by
  let f (v : J.ker) : {u : B // I u = 1} := ⟨v.val + ((1 - I v.val) / I e) • e, by
    simp only [map_add, map_smul, smul_eq_mul]
    field_simp
    ring⟩
  let g (u : {u : B // I u = 1}) : J.ker := ⟨u.val - (J u.val / J e) • e, by
    change J _ = 0
    simp [hj]⟩
  refine ⟨⟨f,g,?_,?_⟩,?_,?_⟩
  · intro v
    apply Subtype.ext
    have hz : J v.val = 0 := v.property
    simp [f,g,hz,hj]
  · intro u
    apply Subtype.ext
    have hz := u.property
    dsimp only [f,g]
    simp only [map_sub, map_smul, smul_eq_mul, hz]
    have id : (1 - (1 - J u.val / J e * I e)) / I e = J u.val / J e := by
      field_simp
      ring
    rw [id]
    abel
  · apply Continuous.subtype_mk
    exact continuous_subtype_val.add (((continuous_const.sub (I.continuous.comp continuous_subtype_val)).div_const _).smul continuous_const)
  · apply Continuous.subtype_mk
    exact continuous_subtype_val.sub (((J.continuous.comp continuous_subtype_val).div_const _).smul continuous_const)

/-- Auxiliary quadratic inequality for the specific inputs in the statement.
Appendix C uses a different form, with both bands in each sector and a
lower bound of 0.030 (see `eq:eftextendedcost`). This lemma does not
establish that bound. -/
theorem extended_neutral_gap (s t : ℝ) :
    0.103 * (s^2 + t^2) ≤ (0.47-0.064)*s^2 - 2*0.075*s*t + (0.24-0.118)*t^2 := by
  nlinarith only [sq_nonneg (303*s-75*t),sq_nonneg t]

/-- If the displayed 0.103 cost bound holds and the residual
linear force has squared dual norm at most 0.618, the extra relaxation
can lower the energy by at most 1.50 local ppm. Both bounds concern the
same additional displacements at fixed remaining data. -/
theorem omitted_drop {drive size delta : ℝ} (hdrive : drive^2 ≤ 0.618)
    (hcost : 0.103 * size^2 - drive * size ≤ delta) : -1.50 ≤ delta := by
  have hl := Estimates.quadratic_drop drive size (q := 0.103) (by norm_num)
  norm_num1 at hl
  linarith

end OM5.AdmissibleProfiles
