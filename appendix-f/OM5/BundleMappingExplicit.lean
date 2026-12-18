module
public import OM5.BundleMappingPeriod

/-! The central multiplier of the projective fibre holonomy, cupped
with the mapping-circle character, gives an explicit three-primary
cocycle. The split magnetic sign characters supply a two-primary
cocycle. These are group cochains with fully determined periods. -/
@[expose] public noncomputable section
namespace OM5.BundleMapping

/-- Integral lift of the central exponent in clock/shift normal order. -/
def multiplier (g h : Deck) := g.u*sign g.s*h.v

theorem multiplier_closed (g h k : Deck) : d2 multiplier g h k=0 := by
  change multiplier h k-multiplier (compose g h) k+multiplier g (compose h k)-multiplier g h=0
  unfold multiplier compose
  rw [sign_add]
  linear_combination -(h.u*sign h.s*k.v)*(sign_sq g.s)

def mixedInteger (g h k : Deck) := multiplier g h*k.s

theorem mixedInteger_closed (g h k l : Deck) : cob3 mixedInteger g h k l=0 := by
  have hm := multiplier_closed g h k
  unfold d2 at hm
  change multiplier h k*l.s-multiplier (g*h) k*l.s+multiplier g (h*k)*l.s-
    multiplier g h*(k.s+l.s)+multiplier g h*k.s=0
  linear_combination l.s*hm

def thirds : ℤ→+Turns where
  toFun n := ↑((n:ℝ)/3)
  map_zero' := by simp
  map_add' m n := by rw [←AddCircle.coe_add];congr 1;push_cast;ring

private theorem map_chain {A B : Type*} [AddCommGroup A] [AddCommGroup B]
    (f : A→+B) (C : Deck→Deck→Deck→A) :
    chain (fun g h k=>f (C g h k))=f (chain C) := by simp [chain]

private theorem map_cob3 {A B : Type*} [AddCommGroup A] [AddCommGroup B]
    (f : A→+B) (C : Deck→Deck→Deck→A) (g h k l : Deck) :
    cob3 (fun a b c=>f (C a b c)) g h k l=f (cob3 C g h k l) := by simp [cob3]

/-- Cup product of the projective central obstruction with the signed
central-return exponent. The value is a third of an integral cocycle. -/
def mixed (g h k : Deck) : Turns := thirds (mixedInteger g h k)

theorem mixed_closed (g h k l : Deck) : cob3 mixed g h k l=0 := by
  unfold mixed;rw [map_cob3,mixedInteger_closed,map_zero]

theorem mixed_normalized : normalized mixed := by
  have hu : (1:Deck).u=0 := rfl
  have hv : (1:Deck).v=0 := rfl
  have hs : (1:Deck).s=0 := rfl
  refine ⟨?_,?_,?_⟩ <;> intros <;> simp [mixed,mixedInteger,multiplier,hu,hv,hs]

theorem mixed_small : chain mixed=↑(1/3:ℝ) := by
  unfold mixed;rw [map_chain,show chain mixedInteger=1 by decide]
  simp [thirds]

theorem mixed_generic : torusCycle mixed=↑(-(1/3:ℝ)) := by
  rw [double_degree mixed mixed_closed mixed_normalized,mixed_small,two_nsmul,←AddCircle.coe_add,
    show (1/3+1/3:ℝ)= -(1/3:ℝ)+1 by ring,AddCircle.coe_add_period]

private theorem int_zero (n : ℤ) : (↑(n:ℝ):Turns)=0 := by simp

theorem mixed_triple (g h k : Deck) : mixed (tripleU g) (tripleU h) (tripleU k)=0 := by
  change (↑(((3*g.u*sign g.s*h.v*k.s:ℤ):ℝ)/3) : Turns)=0
  rw [show ((3*g.u*sign g.s*h.v*k.s:ℤ):ℝ)/3=((g.u*sign g.s*h.v*k.s:ℤ):ℝ) by push_cast;ring]
  exact int_zero _

def toTurns : ℝ→+Turns := QuotientAddGroup.mk' _

theorem cup_turns_closed (a b : Weight) (t : ℝ) (g h k l : Deck) :
    cob3 (fun i j k=>toTurns (cup a b t i j k)) g h k l=0 := by
  rw [map_cob3,cup_coboundary];change (↑((bock a g h*bock b k l:ℤ):ℝ):Turns)=0;exact int_zero _

private theorem cup_zero (a b : Weight) (t : ℝ) :
    normalized (fun g h k=>toTurns (cup a b t g h k)) := by
  have hu : (1:Deck).u=0 := rfl
  have hv : (1:Deck).v=0 := rfl
  have hs : (1:Deck).s=0 := rfl
  refine ⟨?_,?_,?_⟩ <;> intros <;> simp [cup,lift,parity,bock,coeff,hu,hv,hs]

private theorem flatLines_sum (j : ℤ) (t : Fin 3→ℝ) (a b c : Deck) :
    flatLines j t a b c=toTurns (cup (lines j 0) (lines j 1) (t 0) a b c)+
     toTurns (cup (lines j 0) (lines j 2) (t 0) a b c)+
     toTurns (cup (lines j 1) (lines j 2) (t 1) a b c) := by
  simp [flatLines,toTurns,AddCircle.coe_add]

theorem flatLines_closed (j : ℤ) (t : Fin 3→ℝ) (a b c d : Deck) :
    cob3 (flatLines j t) a b c d=0 := by
  have add3 (P Q R : Deck→Deck→Deck→Turns) :
      cob3 (fun a b c=>P a b c+Q a b c+R a b c) a b c d =
      cob3 P a b c d+cob3 Q a b c d+cob3 R a b c d := by unfold cob3;abel_nf;simp only [neg_smul,one_smul,neg_add_rev];abel
  simp_rw [funext (fun a=>funext (fun b=>funext (flatLines_sum j t a b)))]
  rw [add3,cup_turns_closed,cup_turns_closed,cup_turns_closed];simp

theorem flatLines_normalized (j : ℤ) (t : Fin 3→ℝ) : normalized (flatLines j t) := by
  refine ⟨?_,?_,?_⟩ <;> intros <;> rw [flatLines_sum] <;>
    first | simp only [(cup_zero _ _ _).1,add_zero]
          | simp only [(cup_zero _ _ _).2.1,add_zero]
          | simp only [(cup_zero _ _ _).2.2,add_zero]

/-- The magnetic signs on the base cube give the same cocycle on the
threefold fibre cover: tripling an integral sign weight preserves parity. -/
theorem cup_zero_base_triple (a b : Weight) (g h k : Deck) :
    toTurns (cup a b 0 (tripleU g) (tripleU h) (tripleU k))=toTurns (cup a b 0 g h k) := by
  let corr : ℤ := parity h*(a.u*g.u*(3*b.u*k.u+b.v*k.v)+coeff a g*b.u*k.u)
  have eq : cup a b 0 (tripleU g) (tripleU h) (tripleU k)=cup a b 0 g h k+(corr:ℝ) := by
    simp only [cup,lift,bock,coeff,corr,zero_mul,add_zero,parity,tripleU,MonoidHom.coe_mk,OneHom.coe_mk]
    push_cast;ring
  rw [eq,map_add];change _+(↑(corr:ℝ):Turns)=_;rw [int_zero,add_zero]

theorem flatLines_triple (j : ℤ) (g h k : Deck) :
    flatLines j 0 (tripleU g) (tripleU h) (tripleU k)=flatLines j 0 g h k := by
  rw [flatLines_sum,flatLines_sum];simp only [Pi.zero_apply,cup_zero_base_triple]

def explicitClass (j : ℤ) (g h k : Deck) := mixed g h k+flatLines j 0 g h k

theorem explicit_normalized (j : ℤ) : normalized (explicitClass j) := by
  refine ⟨?_,?_,?_⟩ <;> intros <;> unfold explicitClass
  · rw [mixed_normalized.1, (flatLines_normalized _ _).1, add_zero]
  · rw [mixed_normalized.2.1, (flatLines_normalized _ _).2.1, add_zero]
  · rw [mixed_normalized.2.2, (flatLines_normalized _ _).2.2, add_zero]

theorem explicit_closed (j : ℤ) (a b c d : Deck) : cob3 (explicitClass j) a b c d=0 := by
  have eq : cob3 (explicitClass j) a b c d=cob3 mixed a b c d+cob3 (flatLines j 0) a b c d := by
    unfold explicitClass cob3;abel_nf;simp only [neg_smul,one_smul,neg_add_rev];abel
  rw [eq,mixed_closed,flatLines_closed,add_zero]

theorem explicit_small (j : ℤ) : chain (explicitClass j)=↑(1/3+(j:ℝ)/2:ℝ) := by
  rw [AddCircle.coe_add,←mixed_small,←flatLines_period j (0:_)]
  unfold explicitClass chain;abel_nf;simp only [neg_smul,one_smul,neg_add_rev];abel

theorem explicit_generic (j : ℤ) : torusCycle (explicitClass j)=↑(-(1/3:ℝ)) := by
  rw [double_degree _ (explicit_closed j) (explicit_normalized j),explicit_small,two_nsmul,←AddCircle.coe_add,
    show (1/3+(j:ℝ)/2)+(1/3+(j:ℝ)/2)= -(1/3:ℝ)+1+(j:ℝ) by ring,
    AddCircle.coe_add,int_zero,add_zero,AddCircle.coe_add_period]

theorem explicit_cover (j : ℤ) (g h k : Deck) :
    explicitClass j (tripleU g) (tripleU h) (tripleU k)=flatLines j 0 g h k := by
  rw [explicitClass,mixed_triple,flatLines_triple,zero_add]

theorem explicit_branches : chain (explicitClass 0)=↑(1/3:ℝ) ∧ chain (explicitClass 1)=↑(-(1/6:ℝ)) := by
  rw [explicit_small,explicit_small];norm_num
  rw [show (5/6:ℝ)= -(1/6:ℝ)+1 by ring,AddCircle.coe_add_period,AddCircle.coe_neg]

end OM5.BundleMapping
