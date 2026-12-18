module
public import OM5.BundleGlideCharacteristic
public import OM5.BundleCycle

/-! Only the restriction of an ordinary integral four-class is required
on the threefold cover. The finite averaging homotopy then supplies the
differential-character comparison. -/
@[expose] public noncomputable section
namespace OM5.BundleGlide
open BundleMapping
open BundleCanonical (Residue proj rep proj_rep proj_mul δ₂ δ₃ δ₄ primitive transgress)
open BundleCanonical (primitive_defect exact_three)

def positiveOrNegative (negative : Bool) : ℤ := if negative then -1 else 1

/-- Ordinary normalized integral representatives suffice for the
electric Klein pullback. The displayed three conditions are precisely
the ones needed to normalize its averaged 3-cochain. -/
def normalizedLevel (E : Residue→Residue→Residue→Residue→ℤ) :=
  (∀x a b,E x 1 a b=0) ∧ (∀x a b,E x a 1 b=0) ∧ (∀x a b,E x a b 1=0)

def finitePhase (K : Residue→Residue→Residue→Residue→ℤ) (g h k : Deck) : Turns :=
  transgress K (proj g) (proj h) (proj k)

private theorem normalized_transgression (E : Residue→Residue→Residue→Residue→ℤ) (n : normalizedLevel E) :
    normalized (transgress E) := by
  refine ⟨?_,?_,?_⟩ <;> intros
  · simp [transgress,primitive,BundleCanonical.average,n.1]
  · simp [transgress,primitive,BundleCanonical.average,n.2.1]
  · simp [transgress,primitive,BundleCanonical.average,n.2.2]

private theorem finite_normalized (K : Residue→Residue→Residue→Residue→ℤ) (n : normalizedLevel K) :
    normalized (finitePhase K) := by
  have h:=normalized_transgression K n
  change (∀a b,transgress K 1 (proj a) (proj b)=0) ∧
    (∀a b,transgress K (proj a) 1 (proj b)=0) ∧ (∀a b,transgress K (proj a) (proj b) 1=0)
  exact ⟨fun _ _=>h.1 ..,fun _ _=>h.2.1 ..,fun _ _=>h.2.2 ..⟩

private theorem finite_closed (K : Residue→Residue→Residue→Residue→ℤ) (c : ∀a b d e f,δ₄ K a b d e f=0)
    (a b d e : Deck) : cob3 (finitePhase K) a b d e=0 := by
  simpa only [finitePhase,cob3,δ₃,proj_mul] using BundleCanonical.transgress_closed K c (proj a) (proj b) (proj d) (proj e)

/-- Cohomology restriction of K is ±c2(L₀⊕L₁⊕L₂) plus an arbitrary
class pulled from the Klein projection. The correction J is an integral
3-cochain, accommodating any choices of representatives. -/
def integralRestriction (K E : Residue→Residue→Residue→Residue→ℤ) (negative : Bool)
    (m : Residue→*U) (J : Residue→Residue→Residue→ℤ) :=
  ∀a b c d,K (finiteCover a) (finiteCover b) (finiteCover c) (finiteCover d)=
    positiveOrNegative negative*whitney m a b c d+
    E (finiteKlein a) (finiteKlein b) (finiteKlein c) (finiteKlein d)+δ₃ J a b c d

private theorem same_real_period (A B : Residue→Residue→Residue→ℝ) (J : Residue→Residue→Residue→ℤ)
    (h : ∀a b c d,δ₃ A a b c d=δ₃ B a b c d+↑(δ₃ J a b c d)) :
    chain (fun g k j=>toTurns (A (proj g) (proj k) (proj j)))=
    chain (fun g k j=>toTurns (B (proj g) (proj k) (proj j))) := by
  let W (a b c : Residue) := A a b c-B a b c-(J a b c:ℝ)
  have closed (a b c d : Residue) : δ₃ W a b c d=0 := by
    have e:=h a b c d
    simp only [δ₃,W] at e ⊢;push_cast at e;linarith only [e]
  let P (a b : Residue) := BundleCanonical.average (fun x=>W x a b)
  apply (BundleCanonical.periods_of_difference (fun g k=>toTurns (P (proj g) (proj k))) ?_).1
  intro g k j
  have e:=exact_three W closed (proj g) (proj k) (proj j)
  have eq : A (proj g) (proj k) (proj j)=B (proj g) (proj k) (proj j)+δ₂ P (proj g) (proj k) (proj j)+J (proj g) (proj k) (proj j) := by
    dsimp only [W] at e;linarith only [e]
  rw [eq,map_add,map_add,show toTurns (J (proj g) (proj k) (proj j):ℝ)=0 by change (↑(↑_:ℝ):Turns)=0;simp,add_zero]
  simp only [d2,δ₂,proj_mul,map_add,map_sub]

theorem integral_cover_periods (r : Deck→*Joint) (h : fullFaces r)
    (K E : Residue→Residue→Residue→Residue→ℤ)
    (kc : ∀a b c d e,δ₄ K a b c d e=0) (kn : normalizedLevel K)
    (ec : ∀a b c d e,δ₄ E a b c d e=0) (en : normalizedLevel E)
    (negative : Bool) (J : Residue→Residue→Residue→ℤ)
    (classLaw : integralRestriction K E negative (finiteMag r h) J) :
    chain (fun g k j=>finitePhase K (tripleU g) (tripleU k) (tripleU j))=↑(1/2:ℝ) ∧
    chain (finitePhase K)=↑(1/2:ℝ)-torusCycle (finitePhase K) := by
  let m:=finiteMag r h
  let s : ℝ := positiveOrNegative negative
  let A (a b c : Residue) := primitive K (finiteCover a) (finiteCover b) (finiteCover c)
  let R (a b c : Residue) := primitive E (finiteKlein a) (finiteKlein b) (finiteKlein c)
  have ka (a b c d : Residue) : δ₃ A a b c d=(K (finiteCover a) (finiteCover b) (finiteCover c) (finiteCover d):ℝ) := by
    simpa only [δ₃,A,map_mul] using primitive_defect K kc (finiteCover a) (finiteCover b) (finiteCover c) (finiteCover d)
  have er (a b c d : Residue) : δ₃ R a b c d=(E (finiteKlein a) (finiteKlein b) (finiteKlein c) (finiteKlein d):ℝ) := by
    simpa only [δ₃,R,map_mul] using primitive_defect E ec (finiteKlein a) (finiteKlein b) (finiteKlein c) (finiteKlein d)
  obtain ⟨u,v⟩:=finiteMag_axes r h
  let B (a b c : Residue) := s*whitneyLog m a b c+R a b c
  have same (a b c d : Residue) : δ₃ A a b c d=δ₃ B a b c d+↑(δ₃ J a b c d) := by
    have linearity : δ₃ B a b c d=s*δ₃ (whitneyLog m) a b c d+δ₃ R a b c d := by simp only [δ₃,B];ring
    rw [linearity,ka,er,whitney_defect m u v,classLaw]
    push_cast;rfl
  have cover := same_real_period A B J same
  have zero : chain (fun g k j=>toTurns (R (proj g) (proj k) (proj j)))=0 := by
    have zero : finiteKlein (proj x)=1 := rfl
    change chain (fun g k j=>transgress E (finiteKlein (proj g)) (finiteKlein (proj k)) (finiteKlein (proj j)))=0
    have t:=normalized_transgression E en
    simp [chain,zero,t.1,t.2.1,t.2.2]
  let T (g k j : Deck) := magneticCharacter (m.comp BundleCanonical.project) g k j
  have mag : chain T=↑(1/2:ℝ) := magnetic_period _ u v
  have signed : chain (fun g k j=>toTurns (B (proj g) (proj k) (proj j)))=
      (if negative then -chain T else chain T)+chain (fun g k j=>toTurns (R (proj g) (proj k) (proj j))) := by
    cases negative <;> simp only [B,s,positiveOrNegative,Bool.false_eq_true,ite_false,ite_true,
      Int.cast_one,Int.cast_neg,one_mul,neg_one_mul,map_add,map_neg,chain,T] <;>
      simp only [show ∀g k j,toTurns (whitneyLog m (proj g) (proj k) (proj j))=
        magneticCharacter (m.comp BundleCanonical.project) g k j from whitney_pull m] <;> abel
  have half : -(↑(1/2:ℝ):Turns)=↑(1/2:ℝ) := by
    rw [←AddCircle.coe_neg,show -(1/2:ℝ)=1/2+(-1:ℤ) by norm_num,AddCircle.coe_add];simp
  rw [signed,zero,add_zero,mag,half,ite_self] at cover
  have base : chain (fun g k j=>finitePhase K (tripleU g) (tripleU k) (tripleU j))=↑(1/2:ℝ) := by
    have coeTurns (x : ℝ) : toTurns x=(x:Turns) := rfl
    simpa only [A,finitePhase,transgress,cover_proj,coeTurns] using cover
  refine ⟨base,?_⟩
  rw [←base,triple_degree _ (finite_closed K kc) (finite_normalized K kn),
    double_degree _ (finite_closed K kc) (finite_normalized K kn)];abel

/-- A compatible geometric character on the explicit disk determines
the generic value by the boundary law. Neither target period nor a
cochain-level splitting of differential characters is an input. -/
theorem integral_wall_periods (r : Deck→*Joint) (h : fullFaces r)
    (K E : Residue→Residue→Residue→Residue→ℤ)
    (kc : ∀a b c d e,δ₄ K a b c d e=0) (kn : normalizedLevel K)
    (ec : ∀a b c d e,δ₄ E a b c d e=0) (en : normalizedLevel E)
    (negative : Bool) (J : Residue→Residue→Residue→ℤ)
    (classLaw : integralRestriction K E negative (finiteMag r h) J)
    {I : BundleCycle.Cell 4→ℝ} (chi : BundleCycle.Character I)
    (curvature : I BundleCycle.disk=BundleFilling.fillingIntegral BundleFilling.taper)
    (sameBoundary : torusCycle (finitePhase K)=chi.eval (BundleCycle.radialCycle 1)) :
    torusCycle (finitePhase K)=↑(-(1/3:ℝ)) ∧ chain (finitePhase K)=↑(-(1/6:ℝ)) := by
  have g : torusCycle (finitePhase K)=↑(-(1/3:ℝ)) := by simpa only [neg_div] using sameBoundary.trans (BundleCycle.boundary_value chi curvature)
  exact ⟨g,(branches g).2.mp ((integral_cover_periods r h K E kc kn ec en negative J classLaw).2)⟩

end OM5.BundleGlide
