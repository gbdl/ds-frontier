module
public import OM5.BundleFluxGravityCaps

/-! Quaternionic right multiplication turns the explicit section of the four
common sign lines into an entire relative frame. The wall rotation commutes
with this construction and the frame extends over the product caps. -/
@[expose] public noncomputable section
namespace OM5.BundleFluxGravity
open BundleFlux Real

def fourFrame (q : Four) (j : Fin 4) : Four :=
  (![q,![-q 1,q 0,-q 3,q 2],![-q 2,q 3,q 0,-q 1],![-q 3,-q 2,q 1,q 0]] : Fin 4→Four) j

theorem four_gram (q : Four) (i j : Fin 4) :
    ∑k,fourFrame q i k*fourFrame q j k=(if i=j then ∑k,q k^2 else 0) := by
  fin_cases i <;> fin_cases j <;> simp [fourFrame,Fin.sum_univ_succ] <;> ring

theorem four_independent (q : Four) (hq : q≠0) : LinearIndependent ℝ (fourFrame q) := by
  apply Fintype.linearIndependent_iff.mpr
  intro c hc i
  have e (k : Fin 4) := congrFun hc k
  have s : (∑ j,c j*(∑ k,fourFrame q j k*fourFrame q i k))=0 := by
    simp_rw [Finset.mul_sum]
    rw [Finset.sum_comm]
    apply Finset.sum_eq_zero
    intro k _
    simp only [←mul_assoc,←Finset.sum_mul]
    have b : ∑j,c j*fourFrame q j k=0 := by simpa [Finset.sum_apply,Pi.smul_apply,smul_eq_mul] using e k
    rw [b,zero_mul]
  simp [four_gram,mul_ite] at s
  rcases s with h|h
  · exact h
  · exfalso
    apply hq
    funext j
    apply sq_eq_zero_iff.mp
    exact le_antisymm ((Finset.single_le_sum (fun k _=>sq_nonneg (q k)) (Finset.mem_univ j)).trans h.le)
      (sq_nonneg _)

theorem frame_antipodal (q : Four) (j : Fin 4) : fourFrame (-q) j= -fourFrame q j := by
  funext k;fin_cases j <;> fin_cases k <;> simp [fourFrame]

theorem outer_frame (r : Four) (h : ¬∃a b s,periodize r=cap a b s) :
    LinearIndependent ℝ (fourFrame (sectionValue r)) := four_independent _ (fun e=>h ((section_zeros r).mp e))

theorem product_cap_frame (x y : ℝ) (h : x^2+y^2≤1) (n : Three) (hn : 0<∑i,n i^2) :
    LinearIndependent ℝ (fourFrame (capValue x y n)) :=
  four_independent _ (cap_nonzero x y h n hn)

theorem wall_frame (t u v s : ℝ) : LinearIndependent ℝ (fourFrame (wallSection t u v s)) :=
  four_independent _ (wall_never_zero t u v s)

theorem relative_wall_frame (u v s : ℝ) (j : Fin 4) :
    rot s (pad (fourFrame (wallSection 0 u v s) j))=
      pad (fourFrame ![0,0,-1/4,0] j) := by
  funext i;fin_cases i <;> fin_cases j <;>
    simp [fourFrame,wallSection,rotateNormal,pad,rot,phaseC,phaseS] <;>
    first | (ring; done) | linear_combination -1/4 * sin_sq_add_cos_sq (2*π*s)
                         | linear_combination 1/4 * sin_sq_add_cos_sq (2*π*s)

theorem frame_continuous (j : Fin 4) : Continuous (fun q=>fourFrame q j) := by
  fin_cases j <;> unfold fourFrame <;> dsimp <;> fun_prop

end OM5.BundleFluxGravity
