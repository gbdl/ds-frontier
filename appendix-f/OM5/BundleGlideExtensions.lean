module
public import OM5.BundleGlideWall

/-! Two actual extensions of the same three full faces to the small
mapping torus. The distinction is in a fixed frame; both give the
same threefold-cover Chern period. -/
@[expose] public noncomputable section
namespace OM5.BundleGlide
open BundleMapping BundleHolonomy Matrix
open BundleDeterminantLift (circle circle_add)
open BundleMagnetic (half quarter circle_neg)
open scoped ComplexConjugate

private theorem circle_unit (x : ℝ) : circle x * star (circle x)=1 := by
  change circle x*conj (circle x)=1
  rw [Complex.mul_conj']
  simp [BundleDeterminantLift.circle,Complex.norm_exp]

theorem special_split (t : Fin 3→ℝ) (sum : t 0+t 1+t 2=0) (g : Deck) :
    split t g∈specialUnitaryGroup (Fin 3) ℂ := by
  let f := fun i=>lift (lines 1 i) (t i) g
  have total : f 0+f 1+f 2=0 := by
    dsimp [f,lift,coeff,lines]
    push_cast
    linear_combination (g.s:ℝ)*sum
  have prod : circle (f 0)*circle (f 1)*circle (f 2)=1 := by
    rw [←circle_add,←circle_add,total];simp [BundleDeterminantLift.circle]
  have d:=diagonal_unit _ _ _ (circle_unit (f 0)) (circle_unit (f 1)) (circle_unit (f 2)) prod
  convert d using 1
  change (diagonal (fun i=>circle (f i)):M)=diagonal ![circle (f 0),circle (f 1),circle (f 2)]
  congr 1;funext i;fin_cases i <;> rfl

def extensionPhases (alt : Bool) : Fin 3→ℝ :=
  if alt then ![-1/4,-1/4,1/2] else referencePhases

theorem choice_sum (alt : Bool) : extensionPhases alt 0+extensionPhases alt 1+extensionPhases alt 2=0 := by
  cases alt <;> norm_num [extensionPhases,referencePhases]

def witnessMagnetic (alt : Bool) : Deck→*SU where
  toFun g := ⟨split (extensionPhases alt) g,special_split _ (choice_sum alt) g⟩
  map_one' := Subtype.ext (map_one _)
  map_mul' := fun _ _=>Subtype.ext (map_mul _ _ _)

def witnessLift (alt : Bool) : Deck→*Lift := (witnessMagnetic alt).prod wallRepresentation
def witness (alt : Bool) : Deck→*Joint := project.comp (witnessLift alt)

theorem witness_faces (alt : Bool) :
    witnessLift alt forwardU=uLift ∧ witnessLift alt vAxis=vLift ∧
    witnessLift alt (torusDeck 0 0 1)=fullLift := by
  have i : circle 1=1 := by exact_mod_cast BundleDeterminantLift.circle_int 1
  have nz : circle (-(1/2:ℝ))= -1 := by rw [circle_neg,half];norm_num
  refine ⟨Prod.ext (Subtype.ext (split_axes _).1) generic_quotient_frame.1,
    Prod.ext (Subtype.ext (split_axes _).2.1) (congrArg mapH generic_frame.2.1),
    Prod.ext (Subtype.ext ?_) (congrArg mapH generic_frame.2.2)⟩
  change (diagonal (fun k=>circle (lift (lines 1 k) (extensionPhases alt k) (torusDeck 0 0 1))))=vSign
  apply congrArg diagonal;funext k;cases alt <;> fin_cases k <;>
    norm_num [lift,coeff,lines,torusDeck,extensionPhases,referencePhases,half,nz,i,show circle 0=1 by simp [BundleDeterminantLift.circle]]

theorem both_extend (alt : Bool) : fullFaces (witness alt) := by
  obtain ⟨u,v,s⟩:=witness_faces alt
  exact ⟨(congrArg project u).trans same_u_face.symm,congrArg project v,congrArg project s⟩

private theorem half_values (alt : Bool) :
    ((witnessLift alt halfTurn).1:M)=
      if alt then diagonal ![-Complex.I,-Complex.I,-1] else diagonal ![Complex.I,-Complex.I,1] := by
  change split (extensionPhases alt) halfTurn=_
  rw [(split_axes _).2.2]
  have q : circle (-(1/4:ℝ))= -Complex.I := by rw [circle_neg,quarter,Complex.inv_I]
  cases alt <;> apply congrArg diagonal <;> funext i <;> fin_cases i <;>
    norm_num [extensionPhases,referencePhases,q,quarter,half,show circle 0=1 by simp [BundleDeterminantLift.circle]]

/-- The full faces do not specify a unique small-cycle representation
in the displayed fixed frame. Both actual extensions have [1/2] on
their threefold magnetic covers. -/
theorem distinct_extensions :
    witness false≠witness true ∧ ∀a,fullFaces (witness a) ∧
      chain (magneticCharacter ((magneticPart (manuscriptLift (witness a) (both_extend a))).comp tripleU))=↑(1/2:ℝ) := by
  refine ⟨?_,fun a=>⟨both_extend a,(cover_factors (witness a) (both_extend a)).1⟩⟩
  intro eq
  have same : witnessLift false=witnessLift true := by
    apply (manuscript_lift (witness true) (both_extend true)).unique
    · exact ⟨eq,witness_faces false⟩
    · exact ⟨rfl,witness_faces true⟩
  have m:=congrArg (fun f:Deck→*Lift=>((f halfTurn).1:M) 0 0) same
  change ((witnessLift false halfTurn).1:M) 0 0=((witnessLift true halfTurn).1:M) 0 0 at m
  rw [half_values,half_values] at m
  have e:=congrArg Complex.im m
  norm_num at e

end OM5.BundleGlide
