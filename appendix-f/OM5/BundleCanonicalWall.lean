module
public import OM5.BundleCanonicalTransgression

/-! The integral finite-holonomy class read from the wall matrices.
Equality with this integral class suffices for the absolute phases;
there is no numerical phase hypothesis and no choice of a flat refinement.
The independent finite comparison needed for E8 is the pullback of its
universal integral level along the specific holonomy homomorphism. -/
@[expose] public noncomputable section
namespace OM5.BundleCanonical
open BundleMapping
set_option backward.isDefEq.respectTransparency false

theorem wall_closed (a b c d : Residue) : δ₃ phase a b c d=0 := by
  have e := flatLines_closed 1 referencePhases (rep a) (rep b) (rep c) (rep d)
  have m := mixed_closed (rep a) (rep b) (rep c) (rep d)
  have add : ∀g h k,phase (proj g) (proj h) (proj k)=mixed g h k+flatLines 1 referencePhases g h k := by
    intro g h k;rw [phase_pullback _ _ _ 0,chernEvaluation,determinant_mixed]
  have h : cob3 (fun g h k=>phase (proj g) (proj h) (proj k)) (rep a) (rep b) (rep c) (rep d)=0 := by
    simp only [cob3,add] at *
    abel_nf at *
    linear_combination (norm := abel) e+m
  simpa only [cob3,δ₃,proj_mul,proj_rep] using h

/-- Integer characteristic cocycle, with the given orientation, calculated
by a finite integer formula on four residues. Each division is exact. -/
def level (a b c d : Residue) : ℤ := δ₃ finiteNumerator a b c d / 12
def wallLog (a b c : Residue) := (finiteNumerator a b c:ℝ)/12

theorem characteristic (a b c d : Residue) : δ₃ wallLog a b c d=(level a b c d:ℝ) := by
  have e := wall_closed a b c d
  change twelfths (finiteNumerator b c d)-twelfths (finiteNumerator (a*b) c d)+
    twelfths (finiteNumerator a (b*c) d)-twelfths (finiteNumerator a b (c*d))+
    twelfths (finiteNumerator a b c)=0 at e
  simp only [←map_sub,←map_add] at e
  let N:=δ₃ finiteNumerator a b c d
  change (↑((N:ℝ)/12):Turns)=0 at e
  obtain ⟨n,hn⟩ := (AddCircle.coe_eq_zero_iff 1).mp e
  simp only [zsmul_eq_mul,mul_one] at hn
  have div : N=12*n := by exact_mod_cast (show (N:ℝ)=12*(n:ℝ) by linarith)
  have val : level a b c d=n := by change N/12=n;omega
  rw [val]
  change (finiteNumerator b c d:ℝ)/12-(finiteNumerator (a*b) c d:ℝ)/12+
    (finiteNumerator a (b*c) d:ℝ)/12-(finiteNumerator a b (c*d):ℝ)/12+
    (finiteNumerator a b c:ℝ)/12=(n:ℝ)
  dsimp only [N,δ₃] at hn;push_cast at hn;linarith

theorem level_cocycle (a b c d e : Residue) : δ₄ level a b c d e=0 := by
  have z:=complex wallLog a b c d e
  simp only [δ₄,characteristic] at z
  unfold δ₄;exact_mod_cast z

theorem torus_boundary {A : Type*} [AddCommGroup A] (B : Deck→Deck→A) : torusCycle (d2 B)=0 := by
  unfold torusCycle d2
  change _=0
  dsimp only [HMul.hMul,Mul.mul,compose,torusDeck,sign]
  norm_num <;> abel

theorem periods_of_difference {A : Type*} [AddCommGroup A]
    {C D : Deck→Deck→Deck→A} (b : Deck→Deck→A)
    (e : ∀g h k,C g h k=D g h k+d2 b g h k) :
    chain C=chain D ∧ torusCycle C=torusCycle D := by
  have c : chain C=chain D+chain (d2 b) := by unfold chain;simp_rw [e];abel
  have t : torusCycle C=torusCycle D+torusCycle (d2 b) := by unfold torusCycle;simp_rw [e];abel
  rw [cycle,add_zero] at c;rw [torus_boundary,add_zero] at t
  exact ⟨c,t⟩

/-- Cochains may be compared directly at the level of the integral
four-class. The difference J represents any integral coboundary. -/
theorem wall_periods (R : Residue→Residue→Residue→ℝ) (J : Residue→Residue→Residue→ℤ)
    (sameClass : ∀a b c d,δ₃ R a b c d=(level a b c d:ℝ)+(δ₃ J a b c d:ℤ)) :
    let T := fun g h k : Deck => (↑(R (proj g) (proj h) (proj k)):Turns)
    torusCycle T=(↑(-(1/3:ℝ)):Turns) ∧ chain T=(↑(-(1/6:ℝ)):Turns) := by
  let T := fun g h k : Deck => (↑(R (proj g) (proj h) (proj k)):Turns)
  let P := fun g h k : Deck => transgress level (proj g) (proj h) (proj k)
  have eval (V : Residue→Residue→Residue→ℝ) (j : Residue→Residue→Residue→ℤ)
      (h : ∀a b c d,δ₃ V a b c d=(level a b c d:ℝ)+(δ₃ j a b c d:ℤ)) :
      let v := fun g h k : Deck => (↑(V (proj g) (proj h) (proj k)):Turns)
      chain v=chain P ∧ torusCycle v=torusCycle P := by
    obtain ⟨B,hB⟩:=unique_flat level level_cocycle V j h
    apply periods_of_difference (fun g h=>B (proj g) (proj h))
    intro g h k;simpa only [P,d2,δ₂,proj_mul] using hB (proj g) (proj h) (proj k)
  have a:=eval R J sameClass
  have b:=eval wallLog (fun _ _ _=>0) (by intros;rw [characteristic];simp [δ₃])
  have p (g h k : Deck) : (↑(wallLog (proj g) (proj h) (proj k)):Turns)=chernEvaluation 1 0 g h k :=
    phase_pullback g h k 0
  dsimp only at a b
  simp_rw [p] at b
  exact ⟨a.2.trans (b.2.symm.trans (chern_evaluations 1 0).2),
    a.1.trans (b.1.symm.trans (fixed_chern_period 0))⟩

theorem canonical_periods :
    let T:=fun g h k : Deck=>transgress level (proj g) (proj h) (proj k)
    torusCycle T=(↑(-(1/3:ℝ)):Turns) ∧ chain T=(↑(-(1/6:ℝ)):Turns) :=
  wall_periods (primitive level) (fun _ _ _=>0) (by intros;rw [primitive_defect _ level_cocycle];simp [δ₃])

/-- Covers simultaneous changes of base frame for any target group
and any flat group cocycle on that target. -/
theorem conjugate_periods {G A : Type*} [Group G] [AddCommGroup A]
    (ρ : Deck→*G) (C : G→G→G→A) (closed : ∀a b c d,δ₃ C a b c d=0) (u : G) :
    let before := fun g h k=>C (ρ g) (ρ h) (ρ k)
    let after := fun g h k=>C (conjugate u (ρ g)) (conjugate u (ρ h)) (conjugate u (ρ k))
    chain before=chain after ∧ torusCycle before=torusCycle after := by
  apply periods_of_difference (fun g h=>prism C u (ρ g) (ρ h))
  intro g h k
  have e:=conjugate_difference C closed u (ρ g) (ρ h) (ρ k)
  simpa only [d2,δ₂,map_mul] using sub_eq_iff_eq_add'.mp e

end OM5.BundleCanonical
