module
public import OM5.BundleMappingExplicitGlides
public import OM5.BundleMagnetic

/-! The returning magnetic half-circle for the reference potential
at u=v=0 on the special slice. There the factor exp(πi V_m u) in B
is one and the path in the mapping direction has du=0. The x correction
is B² and the remaining t correction contributes C₂. -/
@[expose] public noncomputable section
namespace OM5.BundleMapping
open Matrix PhysicalWall BundleHolonomy
open BundleDeterminantLift (circle circle_add circle_int)
open BundleMagnetic (circle_neg quarter half)
open scoped Matrix

def magneticA : M := magneticReflection
def magneticB : M := magneticReflection*diagonal ku
def magneticX : M := magneticB*magneticB
def magneticT : M := diagonal (kv true)
def correctedMagneticFace : M := magneticT*magneticX*(magneticA*magneticB)
def magneticReturn : M := diagonal ku

theorem magnetic_return :
    magneticX=magneticT ∧ magneticT*magneticX=1 ∧
    correctedMagneticFace*magneticReturn=1 ∧ magneticReturn*correctedMagneticFace=1 ∧
    magneticReturn^2=magneticT := by
  refine ⟨?_,?_,?_,?_,?_⟩ <;> ext i j <;> fin_cases i <;> fin_cases j <;>
    norm_num [magneticX,magneticA,magneticB,magneticT,correctedMagneticFace,magneticReturn,ku,kv,
      magneticReflection,pow_two,Matrix.mul_apply,Matrix.vecMul,dotProduct,Matrix.diagonal_apply,
      Fin.sum_univ_succ,Matrix.one_apply,Complex.I_sq]

def referencePhases : Fin 3→ℝ := ![1/4,-1/4,0]

def magneticLines (j : ℤ) (t : Fin 3→ℝ) (g : Deck) : M :=
  diagonal fun i=>circle (lift (lines j i) (t i) g)

theorem magnetic_lines_law (j : ℤ) (t : Fin 3→ℝ) (g h : Deck) :
    magneticLines j t (g*h)=magneticLines j t g*magneticLines j t h := by
  rw [magneticLines,magneticLines,magneticLines,Matrix.diagonal_mul_diagonal]
  congr 1;funext i
  have e:=lift_delta (lines j i) (t i) g h
  change circle _=circle _*circle _
  rw [show lift (lines j i) (t i) (g*h)=lift (lines j i) (t i) g+
      lift (lines j i) (t i) h+(-(bock (lines j i) g h):ℤ) by push_cast;linarith only [e],
    circle_add,circle_int,mul_one,circle_add]

theorem magnetic_reference_faces (v : Bool) :
    let j : ℤ := if v then 1 else 0
    magneticU=zeta • magneticLines j referencePhases ⟨1,0,0⟩ ∧
    diagonal (kv v)=magneticLines j referencePhases ⟨0,1,0⟩ ∧
    magneticReturn=magneticLines j referencePhases ⟨0,0,1⟩ := by
  intro j
  have h : circle (-(1/2:ℝ))= -1 := by rw [circle_neg,half];norm_num
  have q : circle (-(1/4:ℝ))= -Complex.I := by rw [circle_neg,quarter,Complex.inv_I]
  have z : circle 0=1 := by simp [BundleDeterminantLift.circle]
  rw [magnetic_u_uncubed]
  cases v <;> refine ⟨?_,?_,?_⟩
  all_goals
    first | apply congrArg (fun m:M=>zeta • m) | skip
    unfold magneticLines
    first | unfold magneticReturn | skip
    congr 1;funext i;fin_cases i <;>
      norm_num [lines,referencePhases,j,lift,coeff,ku,kv,half,quarter,h,q,z]

end OM5.BundleMapping
