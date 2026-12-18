module
public import OM5.BundleMappingExplicitDeterminant
public import OM5.BundleMappingExplicitMagnetic

/-! The neutral E6 return has zero evaluation for every normalized
group cocycle, since opposite covers kill different generators. Thus
the explicit mixed delta can be added to the actual magnetic signs
without choosing a reference torus period. -/
@[expose] public noncomputable section
namespace OM5.BundleMapping
open BundleHolonomy

theorem electric_central (g : Triple) : Commute wz g := by
  show wz*g=g*wz;funext i
  change wz i*g i=g i*wz i
  fin_cases i
  · exact (Z_central _).eq
  · exact (one_mul _).trans (mul_one _).symm
  · exact (one_mul _).trans (mul_one _).symm

def neutralRep : Deck→*H where
  toFun g := mapH wz^g.s*wallRepresentation g
  map_one' := by change mapH wz^(0:ℤ)*wallRepresentation 1=1;simp
  map_mul' g h := by
    change mapH wz^(g.s+h.s)*wallRepresentation (g*h)=_ * _
    have c := ((electric_central (suWords g)).map (QuotientGroup.mk' centralSubgroup)).zpow_left h.s
    change Commute (mapH wz ^ h.s) (wallRepresentation g) at c
    rw [zpow_add,map_mul];simp [mul_assoc,←mul_assoc (mapH wz^h.s),c.eq]

theorem neutral_generic_return : neutralRep (torusDeck 0 0 1)=1 := by
  have ww : wz^3=1 := by
    funext i;change (wz i)^3=1;fin_cases i
    · exact Z_order.1
    · exact one_pow _
    · exact one_pow _
  change mapH wz^(2:ℤ)*mapH (suWords (torusDeck 0 0 1))=1
  rw [generic_frame.2.2];change mapH wz^(2:ℕ)*mapH wz=1
  rw [←pow_succ,show (2+1:ℕ)=3 by decide]
  exact congrArg (QuotientGroup.mk' centralSubgroup) ww |>.trans (map_one _) |> (by simpa only [map_pow,mapH] using ·)

theorem neutral_cover_u : neutralRep (tripleU x)=1 := by
  change mapH wz^(0:ℤ)*wallRepresentation (tripleU x)=1
  rw [mapping_klein,show kleinProjection x=1 from rfl,map_one,zpow_zero,one_mul]

/-- The baseline is uniquely zero for every normalized class of the
neutral representation, without assuming its value on either cover. -/
theorem neutral_zero {A : Type*} [AddCommGroup A] (F : H→H→H→A) (norm : normalized F)
    (closed : ∀a b c d,F b c d-F (a*b) c d+F a (b*c) d-F a b (c*d)+F a b c=0) :
    chain (fun g h k=>F (neutralRep g) (neutralRep h) (neutralRep k))=0 := by
  let C (g h k : Deck):=F (neutralRep g) (neutralRep h) (neutralRep k)
  have n : normalized C := by
    refine ⟨?_,?_,?_⟩ <;> intros <;> simp [C,norm.1,norm.2.1,norm.2.2]
  have c (a b u d : Deck) : cob3 C a b u d=0 := by simp only [C,cob3,map_mul];apply closed
  have d := double_degree C c n
  have t := triple_degree C c n
  have d0 : torusCycle C=0 := by simp [torusCycle,C,neutral_generic_return,norm.1,norm.2.1,norm.2.2]
  have t0 : chain (fun g h k=>C (tripleU g) (tripleU h) (tripleU k))=0 := by
    simp [chain,C,neutral_cover_u,norm.1,norm.2.1,norm.2.2]
  rw [d0] at d;rw [t0] at t
  change chain C=0
  calc chain C=3 • chain C-2 • chain C := by abel
       _=0 := by rw [←d,←t];simp

/-- The two Chern contributions computed from the determinant and line
transition data. The fixed gluing is j=1, the alternate has j=0. -/
def chernEvaluation (j : ℤ) (y : ℝ) (g h k : Deck) : Turns :=
  determinantChange g h k y+flatLines j referencePhases g h k

theorem chern_evaluations (j : ℤ) (y : ℝ) :
    chain (chernEvaluation j y)=↑(1/3+(j:ℝ)/2:ℝ) ∧ torusCycle (chernEvaluation j y)=↑(-(1/3:ℝ)) := by
  have s : chain (chernEvaluation j y)=chain mixed+chain (flatLines j referencePhases) := by
    unfold chernEvaluation chain;simp_rw [determinant_mixed];abel
  rw [mixed_small,flatLines_period,←AddCircle.coe_add] at s
  refine ⟨s,?_⟩
  have zero (g h k : Deck) (a b c : ℤ) : flatLines j referencePhases
      (torusDeck g.u g.v a) (torusDeck h.u h.v b) (torusDeck k.u k.v c)=0 := by
    simp [flatLines,cup,bock,parity,torusDeck]
  rw [←mixed_generic];unfold torusCycle chernEvaluation;simp_rw [determinant_mixed]
  have z (a b c d e f h i k : ℤ) :
      flatLines j referencePhases (torusDeck a b c) (torusDeck d e f) (torusDeck h i k)=0 :=
    zero ⟨a,b,0⟩ ⟨d,e,0⟩ ⟨h,i,0⟩ c f k
  simp only [z,add_zero]

theorem fixed_chern_period (y : ℝ) : chain (chernEvaluation 1 y)=↑(-(1/6:ℝ)) := by
  rw [(chern_evaluations 1 y).1,show (1/3+(1:ℤ)/2:ℝ)= -(1/6:ℝ)+1 by norm_num,AddCircle.coe_add_period]

end OM5.BundleMapping
