module
public import OM5.BundleFrameExceptional

/-! The physical quotient action preserves the same determinant cubic and
Hermitian form as the compensating frame. -/
@[expose] public noncomputable section
namespace OM5.BundleFrame.Exceptional
open Matrix BundleProjector Cubic Weyl BundleHolonomy
open scoped Matrix Kronecker
set_option backward.isDefEq.respectTransparency false

def action (g : H) (x : Trip) : Trip := fun i a b=>((representation g i) *ᵥ coordinates (x i)) (a,b)

theorem action_of_lift (g : Triple) (x : Trip) : action (mapH g) x=
    fun i=>(g i : Mat I₃)*x i*(g (i+1):Mat I₃)ᴴ := by
  funext i a b;exact congrFun (blocks_act g i (x i)) (a,b)

theorem action_preserves (g : H) (x : Trip) : invariant (action g x)=invariant x := by
  obtain ⟨t,rfl⟩ := QuotientGroup.mk'_surjective centralSubgroup g
  change invariant (action (mapH t) x)=_
  have det1 (i : I₃) : (t i).val.det=1 := (Matrix.mem_specialUnitaryGroup_iff.mp (t i).property).2
  have unit (i : I₃) : (t i).valᴴ*(t i).val=1 :=
    Matrix.mem_unitaryGroup_iff'.mp (Matrix.mem_specialUnitaryGroup_iff.mp (t i).property).1
  have join (i j k : I₃) (A B : Mat I₃) :
      ((t i).val*A*(t j).valᴴ)*((t j).val*B*(t k).valᴴ)=(t i).val*(A*B)*(t k).valᴴ := by
    calc _=(t i).val*A*((t j).valᴴ*(t j).val)*B*(t k).valᴴ := by simp only [mul_assoc]
         _=_ := by rw [unit,mul_one];simp only [mul_assoc]
  rw [action_of_lift,invariant,invariant]
  simp only [det_mul,det_conjTranspose,det1,star_one,mul_one,one_mul]
  congr 1
  change ((((t 0).val*x 0*(t 1).valᴴ)*((t 1).val*x 1*(t 2).valᴴ))*
    ((t 2).val*x 2*(t 0).valᴴ)).trace=_
  rw [join,join,trace_mul_cycle,unit,one_mul]

theorem unitary_blocks (g : H) (i : I₃) : representation g i∈Matrix.unitaryGroup I₉ ℂ := by
  obtain ⟨t,rfl⟩ := QuotientGroup.mk'_surjective centralSubgroup g
  change (t i).val ⊗ₖ (t (i+1)).val.map (starRingEnd ℂ)∈_
  have unit (j : I₃) : (t j).valᴴ*(t j).val=1 :=
    Matrix.mem_unitaryGroup_iff'.mp (Matrix.mem_specialUnitaryGroup_iff.mp (t j).property).1
  have adj (A : Mat I₃) : (A.map (starRingEnd ℂ))ᴴ=Aᴴ.map (starRingEnd ℂ) := by ext a b;rfl
  rw [Matrix.mem_unitaryGroup_iff',Matrix.star_eq_conjTranspose,Matrix.conjTranspose_kronecker,
    ←Matrix.mul_kronecker_mul,adj,←Matrix.map_mul,unit,unit,Matrix.map_one _ (by simp) (by simp),Matrix.one_kronecker_one]

def physicalTriple (p : Cube) : Triple := ![⟨q p,special_unitary _ _ _⟩,1,1]
def physicalH (p : Cube) := mapH (physicalTriple p)

theorem physical_action (p : Cube) (x : Trip) :
    action (physicalH p) x=![q p*x 0,x 1,x 2*(q p)ᴴ] := by
  rw [physicalH,action_of_lift]
  funext i;fin_cases i <;> simp [physicalTriple]

theorem physical_unitary_cubic (p : Cube) :
    (∀i : I₃,representation (physicalH p) i∈Matrix.unitaryGroup I₉ ℂ) ∧
    (∀x : Trip,invariant (![q p*x 0,x 1,x 2*(q p)ᴴ]:Trip)=invariant x) :=
  ⟨unitary_blocks _,fun x=>physical_action p x ▸ action_preserves (physicalH p) x⟩

end OM5.BundleFrame.Exceptional
