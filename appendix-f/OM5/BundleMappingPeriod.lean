module
public import OM5.BundleMappingDouble

/-! The two covering evaluations for the fixed and alternate magnetic
gluing. The input explicitly compares pulled-back class representatives
up to a coboundary; a numerical triple-cover period is never assumed. -/
@[expose] public noncomputable section
namespace OM5.BundleMapping

abbrev Turns := AddCircle (1:ℝ)

def flatLines (j : ℤ) (t : Fin 3→ℝ) (g h k : Deck) : Turns :=
  ↑(cup (lines j 0) (lines j 1) (t 0) g h k+cup (lines j 0) (lines j 2) (t 0) g h k+
    cup (lines j 1) (lines j 2) (t 1) g h k)

theorem flatLines_period (j : ℤ) (t : Fin 3→ℝ) : chain (flatLines j t)=↑((j:ℝ)/2) := by
  rw [←magnetic_pairing j t]
  unfold chain flatLines flatC2 chain
  simp only [AddCircle.coe_add,AddCircle.coe_sub,AddCircle.coe_neg];abel

theorem small_from_restriction {G : Type*} [Group G] (C : Deck→Deck→Deck→Turns)
    (closed : ∀g h k l,cob3 C g h k l=0) (norm : normalized C) (F : G→G→G→Turns) (fnorm : normalized F)
    (ρ : Deck→*G) (u3 : ρ forwardU^3=1) (j : ℤ) (t : Fin 3→ℝ) (D : Deck→Deck→Turns)
    (restrictC : ∀g h k,C (tripleU g) (tripleU h) (tripleU k)=
      flatLines j t g h k+F (ρ (tripleU g)) (ρ (tripleU h)) (ρ (tripleU k))+d2 D g h k) :
    chain C=↑((j:ℝ)/2)-torusCycle C := by
  have expand : chain (fun g h k=>C (tripleU g) (tripleU h) (tripleU k))=
      chain (flatLines j t)+chain (fun g h k=>F (ρ (tripleU g)) (ρ (tripleU h)) (ρ (tripleU k)))+chain (d2 D) := by
    unfold chain; simp_rw [restrictC];abel
  rw [klein_period ρ u3 F fnorm.1 fnorm.2.1 fnorm.2.2,cycle,add_zero,add_zero,flatLines_period,
    triple_degree C closed norm] at expand
  rw [←expand,double_degree C closed norm];abel

theorem branches {h generic : Turns} (generic_value : generic=↑(-(1/3:ℝ))) :
    (h=↑((0:ℝ)/2)-generic ↔ h=↑(1/3:ℝ)) ∧ (h=↑((1:ℝ)/2)-generic ↔ h=↑(-(1/6:ℝ))) := by
  rw [generic_value]
  constructor
  · congr 1;rw [←AddCircle.coe_sub];congr 1;ring
  · congr 1;rw [←AddCircle.coe_sub,show 1/2- -(1/3:ℝ)= -(1/6:ℝ)+1 by ring,AddCircle.coe_add_period]

end OM5.BundleMapping
