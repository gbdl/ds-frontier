module
public import OM5.BundleFluxPeriods

/-! The singular loci of the small sweep and the involution on their
caps. Work first on the parameter torus and then identify the four
covering circles into two orbits. -/
@[expose] public noncomputable section
namespace OM5.BundleFlux
open Set

def quarter (a : Bool) : UnitAddCircle := if a then ((3/4:ℝ):UnitAddCircle) else ((1/4:ℝ):UnitAddCircle)

theorem quarter_add (a : Bool) : quarter a+halfTurn=quarter (!a) := by
  cases a
  · change ((1/4+1/2:ℝ):UnitAddCircle)=((3/4:ℝ):UnitAddCircle); norm_num
  · change ((3/4+1/2:ℝ):UnitAddCircle)=((1/4:ℝ):UnitAddCircle)
    rw [show (3/4+1/2:ℝ)=1/4+1 by norm_num,AddCircle.coe_add,AddCircle.coe_period,add_zero]

theorem quarter_neg (a : Bool) : -quarter a=quarter (!a) := by
  have l : -quarter false=quarter true := by
    change ((-(1/4):ℝ):UnitAddCircle)=((3/4:ℝ):UnitAddCircle)
    rw [show (-(1/4):ℝ)=3/4-1 by norm_num,AddCircle.coe_sub,AddCircle.coe_period,sub_zero]
  cases a
  · exact l
  · rw [←l,neg_neg]; rfl

theorem quarter_injective : Function.Injective quarter := by
  have n : quarter false≠quarter true := by
    intro h
    have := (AddCircle.coe_eq_coe_iff_of_mem_Ico (p:=(1:ℝ)) (by norm_num : (1/4:ℝ)∈Ico 0 (0+1))
      (by norm_num : (3/4:ℝ)∈Ico 0 (0+1))).mp h
    norm_num at this
  intro a b e
  cases a <;> cases b <;> simp_all

theorem quarter_fixed (x : UnitAddCircle) : -(x+halfTurn)=x ↔ ∃ a, x=quarter a := by
  constructor
  · obtain ⟨r,hr,rfl⟩:=AddCircle.eq_coe_Ico x
    intro e
    have z : ((2*r+1/2 : ℝ):UnitAddCircle)=0 := by
      rw [show 2*r+1/2=r+(r+1/2) by ring,AddCircle.coe_add]
      change (r:UnitAddCircle)+((r:UnitAddCircle)+halfTurn)=0
      exact (congrArg (fun t=>t+((r:UnitAddCircle)+halfTurn)) e.symm).trans (neg_add_cancel _)
    obtain ⟨j,hj⟩:=(AddCircle.coe_eq_zero_iff (1:ℝ)).mp z
    rw [zsmul_eq_mul,mul_one] at hj
    have lo : 0<(j:ℝ) := by linarith only [hr.1,hj]
    have hi : (j:ℝ)<3 := by linarith only [hr.2,hj]
    have lo' : (0:ℤ)<j := by exact_mod_cast lo
    have hi' : j<(3:ℤ) := by exact_mod_cast hi
    have casesJ : j=1 ∨ j=2 := by omega
    rcases casesJ with rfl|rfl
    · exact ⟨false,congrArg (fun t:ℝ=>(t:UnitAddCircle)) (by push_cast at hj; linarith only [hj] : r=1/4)⟩
    · exact ⟨true,congrArg (fun t:ℝ=>(t:UnitAddCircle)) (by push_cast at hj; linarith only [hj] : r=3/4)⟩
  · rintro ⟨a,rfl⟩; rw [quarter_add,quarter_neg,Bool.not_not]

def cap (a b : Bool) (s : UnitAddCircle) : Torus×ℝ := (![quarter a,quarter b,s],1/4)
def shiftU (p : Torus×ℝ) : Torus×ℝ := (![p.1 0+halfTurn,p.1 1,p.1 2],p.2)

theorem cap_action (a b : Bool) (s : UnitAddCircle) :
    flip (cap a b s)=cap (!a) (!b) (s+halfTurn) ∧
    halve (cap a b s)=cap (!a) (!b) (s+halfTurn) ∧
    shiftU (cap a b s)=cap (!a) b s := by
  split_ands <;> apply Prod.ext
  · funext i; fin_cases i
    · exact quarter_add a
    · exact quarter_add b
    · rfl
  · norm_num [flip,cap]
  · funext i; fin_cases i <;> simp [halve,cap,quarter_neg]
  · rfl
  · funext i; fin_cases i <;> simp [shiftU,cap,quarter_add]
  · rfl

theorem singular_circles (p : Torus×ℝ) :
    halve (flip p)=p ↔ ∃ a b s,p=cap a b s := by
  constructor
  · intro h
    have a := congrArg (fun q : Torus×ℝ=>q.1 0) h
    have b := congrArg (fun q : Torus×ℝ=>q.1 1) h
    have z := congrArg Prod.snd h
    change 1/2-p.2=p.2 at z
    obtain ⟨a,ha⟩ := (quarter_fixed _).mp a
    obtain ⟨b,hb⟩ := (quarter_fixed _).mp b
    refine ⟨a,b,p.1 2,Prod.ext ?_ (by change p.2=1/4;linarith only [z])⟩
    funext i;fin_cases i
    · exact ha
    · exact hb
    · rfl
  · rintro ⟨a,b,s,rfl⟩
    rw [(cap_action ..).1,(cap_action ..).2.1,Bool.not_not,Bool.not_not,add_assoc,halfTurn_twice,add_zero]

/-- The orbit of a cap circle is labelled by a XOR b. The half-u
translation exchanges the two physical cap circles. -/
theorem cap_pairs (a b c d : Bool) :
    ((a=c ∧ b=d) ∨ ((!a)=c ∧ (!b)=d) ↔ Bool.xor a b=Bool.xor c d) ∧
    Bool.xor (!a) b= !(Bool.xor a b) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem mod_two_cap_sum (l : Bool→ZMod 2) (same : l true=l false) :
    (∑a,l a)=0 := by rw [Fintype.sum_bool,same,←two_mul,show (2:ZMod 2)=0 by decide,zero_mul]

end OM5.BundleFlux
