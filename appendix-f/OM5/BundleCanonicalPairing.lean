module
public import OM5.BundleCanonicalWall

/-! An integral four-chain testing the restriction of an external level.
Its boundary is 1728 copies of the image of the small fundamental
three-cycle. Hence its evaluation modulo 1728 is well-defined on integral
four-cohomology. This test can hold even for unequal integral classes. -/
@[expose] public noncomputable section
namespace OM5.BundleCanonical
open BundleMapping
set_option backward.isDefEq.respectTransparency false
abbrev FourClass := Residue→Residue→Residue→Residue→ℤ

theorem order : Fintype.card Residue=1728 := by
  let e : Residue ≃ ZMod 12 × ZMod 12 × ZMod 12 :=
    ⟨fun a=>(a.u,a.v,a.s),fun a=>⟨a.1,a.2.1,a.2.2⟩,fun _=>rfl,fun _=>rfl⟩
  rw [Fintype.card_congr e];norm_num [ZMod.card]

def pairing (K : FourClass) := chain (fun g h k=>∑a:Residue,K a (proj g) (proj h) (proj k))
def unitPhase : ℤ→+Turns where
  toFun n:=↑((n:ℝ)/1728)
  map_zero' := by simp
  map_add' m n:=by rw [←AddCircle.coe_add];congr 1;push_cast;ring

theorem small_evaluation (K : FourClass) :
    chain (fun g h k=>transgress K (proj g) (proj h) (proj k))=unitPhase (pairing K) := by
  have e (g h k : Deck) : transgress K (proj g) (proj h) (proj k)=
      unitPhase (∑a:Residue,K a (proj g) (proj h) (proj k)) := by
    change (↑((∑a:Residue,(K a (proj g) (proj h) (proj k):ℝ))/(Fintype.card Residue:ℝ)):Turns)=↑(((∑a:Residue,K a (proj g) (proj h) (proj k):ℤ):ℝ)/1728)
    rw [order,Int.cast_sum];norm_num
  simp only [pairing,chain,e,map_add,map_sub,map_neg]

/-- Chain-level boundary identity, on *every* integral three-cochain. -/
theorem filling_boundary (J : Residue→Residue→Residue→ℤ) :
    pairing (δ₃ J)=1728*chain (fun g h k=>J (proj g) (proj h) (proj k)) := by
  let B (h k : Residue) := ∑x:Residue,J x h k
  have s (g h k : Residue) : ∑x:Residue,δ₃ J x g h k=1728*J g h k-δ₂ B g h k := by
    have shift : (∑x:Residue,J (x*g) h k)=∑x:Residue,J x h k := Equiv.sum_comp (Equiv.mulRight g) (fun x=>J x h k)
    simp only [δ₃,Finset.sum_add_distrib,Finset.sum_sub_distrib,Finset.sum_const,Finset.card_univ,
      order,nsmul_eq_mul,shift,δ₂,B];ring
  have e := cycle (fun g h=>B (proj g) (proj h))
  simp only [pairing,chain,s,δ₂,B] at *
  simp only [d2,proj_mul,B] at e
  linarith

theorem cohomologous_pairing (K : FourClass) (J : Residue→Residue→Residue→ℤ) :
    pairing (fun g h k l=>K g h k l+δ₃ J g h k l)%1728=pairing K%1728 := by
  have a : pairing (fun g h k l=>K g h k l+δ₃ J g h k l)=pairing K+pairing (δ₃ J) := by
    simp only [pairing,Finset.sum_add_distrib,chain];abel
  rw [a,filling_boundary];omega

private theorem phase_test (n : ℤ) : unitPhase n=(↑(-(1/6:ℝ)):Turns) ↔ n%1728=1440 := by
  constructor
  · intro h
    have z : (↑((n:ℝ)/1728-(-(1/6:ℝ))):Turns)=0 := by
      change (↑((n:ℝ)/1728):Turns)=_ at h
      rw [AddCircle.coe_sub,h,sub_self]
    obtain ⟨m,e⟩ := (AddCircle.coe_eq_zero_iff 1).mp z
    simp only [zsmul_eq_mul,mul_one] at e
    have nval : n=1728*m-288 := by exact_mod_cast (show (n:ℝ)=1728*(m:ℝ)-288 by linarith)
    omega
  · intro e
    let m:=n/1728+1
    have nval : n=1728*m-288 := by dsimp only [m];omega
    have h : (n:ℝ)/1728= -(1/6:ℝ)+(m:ℝ) := by
      have hr : (n:ℝ)=1728*(m:ℝ)-288 := by exact_mod_cast nval
      linarith
    change (↑((n:ℝ)/1728):Turns)=_
    rw [h,AddCircle.coe_add];simp

/-- The concrete wall level has the required integral residue. -/
theorem wall_residue : pairing level%1728=1440 := by
  apply (phase_test _).mp
  rw [←small_evaluation];exact canonical_periods.2

def normalizedLast (K : FourClass) :=
  (∀x h k,K x 1 h k=0) ∧ (∀x g k,K x g 1 k=0) ∧ (∀x g h,K x g h 1=0)

/-- For every normalized integral four-cocycle on this group the two
physical cycle evaluations agree with the computed model *iff* one
finite integer congruence holds. No equality to the entire extension
of the wall's four-class on the finite group is required. -/
theorem level_test (K : FourClass) (closed : ∀a b c d e,δ₄ K a b c d e=0) (norm : normalizedLast K) :
    let T:=fun g h k : Deck=>transgress K (proj g) (proj h) (proj k)
    (torusCycle T=(↑(-(1/3:ℝ)):Turns) ∧ chain T=(↑(-(1/6:ℝ)):Turns)) ↔
      pairing K%1728=pairing level%1728 := by
  let T:=fun g h k : Deck=>transgress K (proj g) (proj h) (proj k)
  have cl (g h k l : Deck) : cob3 T g h k l=0 := by
    simpa only [cob3,δ₃,T,proj_mul] using transgress_closed K closed (proj g) (proj h) (proj k) (proj l)
  have n : normalized T := by
    have o : proj 1=1 := rfl
    refine ⟨?_,?_,?_⟩ <;> intros <;> simp [T,transgress,primitive,average,o,norm.1,norm.2.1,norm.2.2]
  rw [wall_residue,←phase_test,←small_evaluation]
  change (torusCycle T=_ ∧ chain T=_) ↔ chain T=_
  refine ⟨And.right,fun h=>⟨?_,h⟩⟩
  rw [double_degree _ cl n,h,two_nsmul,←AddCircle.coe_add]
  congr 1;ring

/-- Any discrepancy inflated solely from the base-circle coordinate is
invisible on the explicit integral four-chain, even before reduction. -/
theorem base_invisible (f : ZMod 12→ZMod 12→ZMod 12→ZMod 12→ℤ) :
    pairing (fun a b c d=>f a.s b.s c.s d.s)=0 := by
  unfold pairing chain
  simp [x,y,z,xTop,yTop,xyTop,proj]

end OM5.BundleCanonical
