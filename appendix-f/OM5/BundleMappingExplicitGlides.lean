module
public import OM5.BundleMappingExplicitJoint
public import OM5.BundleFluxPullback

/-! The corrected small glide. The geometric deck correction following
A∘B is the full x identification and one t deck translation. Its E6
matrix is B², since the t face is trivial. Returns use inverse face
identifications. The common constant conjugation by J then gives the
positive clock and shift used for the multiplier and Chern cochains. -/
@[expose] public noncomputable section
namespace OM5.BundleMapping
open PhysicalWall BundleHolonomy Matrix
open scoped Matrix ComplexConjugate

def conjugateEntries (m : M) : M := fun i j=>conj (m i j)
def twistBlocks (v : Fin 3→M) : Fin 3→M :=
  ![conjugateEntries (v 0),conjugateEntries (v 2),conjugateEntries (v 1)]

def aFace : Fin 3→M := ![zeta • (1:M),1,1]
def bFace : Fin 3→M := ![reflection,fibreShift*reflection,inverseShift*reflection]
def xFace : Fin 3→M := bFace*twistBlocks bFace
def correctedFace : Fin 3→M := xFace*(aFace*twistBlocks bFace)
def rawReturn : Fin 3→M := ![zeta^2 • reflection,fibreShift*reflection,inverseShift*reflection]
def changeFrame (m : M) := reflection*m*reflection

private theorem reflect_identities :
    reflection*reflection=1 ∧ changeFrame fibreShift=inverseShift ∧ changeFrame inverseShift=fibreShift ∧
    changeFrame (clock^2)=clock := by
  have r:=zeta_root.pow_eq_one
  refine ⟨?_,?_,?_,?_⟩ <;> ext i j <;> fin_cases i <;> fin_cases j <;>
    norm_num [reflection,changeFrame,fibreShift,inverseShift,PhysicalWall.cycle,clock,pow_succ,Matrix.mul_apply,
      Matrix.vecMul,dotProduct,Matrix.diagonal_apply,Fin.sum_univ_succ,Matrix.one_apply] <;> linear_combination zeta*r

private theorem real_glides : twistBlocks bFace = ![reflection,inverseShift*reflection,fibreShift*reflection] := by
  funext n;fin_cases n <;> ext i j <;> fin_cases i <;> fin_cases j <;>
    norm_num [twistBlocks,conjugateEntries,bFace,fibreShift,inverseShift,PhysicalWall.cycle,reflection,pow_succ,Matrix.mul_apply,
      Matrix.vecMul,dotProduct,Fin.sum_univ_succ,Matrix.one_apply]

theorem corrected_glide :
    xFace= ![1,inverseShift,fibreShift] ∧ correctedFace= ![zeta • reflection,fibreShift*reflection,inverseShift*reflection] ∧
    correctedFace*rawReturn=1 ∧ rawReturn*correctedFace=1 := by
  have r : zeta*zeta^2=1 := by linear_combination zeta_root.pow_eq_one
  have jj:=reflect_identities.1
  have a (w : M) : reflection*w*reflection=changeFrame w := rfl
  have s₀ := shift_data.1
  have s₁ : fibreShift*fibreShift=inverseShift := by change _=fibreShift^2;rw [pow_two]
  have s₂ : inverseShift*inverseShift=fibreShift := by
    change fibreShift^2*fibreShift^2=fibreShift
    rw [←pow_add,show (2+2:ℕ)=3+1 by decide,pow_succ,s₀,one_mul]
  have ss₁ : fibreShift*inverseShift=1 := by change fibreShift*fibreShift^2=1;rw [←pow_succ',s₀]
  have ss₂ : inverseShift*fibreShift=1 := by change fibreShift^2*fibreShift=1;rw [←pow_succ,s₀]
  have xx : xFace= ![1,inverseShift,fibreShift] := by
    rw [xFace,real_glides];funext i;fin_cases i
    · exact jj
    · change (fibreShift*reflection)*(inverseShift*reflection)=inverseShift
      rw [mul_assoc,←mul_assoc reflection,a,reflect_identities.2.2.1,s₁]
    · change (inverseShift*reflection)*(fibreShift*reflection)=fibreShift
      rw [mul_assoc,←mul_assoc reflection,a,reflect_identities.2.1,s₂]
  have cc : correctedFace= ![zeta • reflection,fibreShift*reflection,inverseShift*reflection] := by
    rw [correctedFace,xx,real_glides];funext i;fin_cases i <;>
      simp [aFace,smul_mul,←mul_assoc,s₁,s₂]
  refine ⟨xx,cc,?_,?_⟩ <;> rw [cc] <;> funext i <;> fin_cases i <;>
    simp [rawReturn,smul_mul,mul_smul_comm,smul_smul,jj,r,mul_comm (zeta^2) zeta,mul_assoc,
      ←mul_assoc reflection,a,reflect_identities.2.2.1,reflect_identities.2.1,ss₁,ss₂]

theorem return_basis :
    changeFrame (clock^2)=clock ∧ changeFrame inverseShift=fibreShift ∧
    (fun i=>changeFrame (rawReturn i))=blockWords ⟨0,0,1⟩ := by
  refine ⟨reflect_identities.2.2.2,reflect_identities.2.2.1,?_⟩
  rw [blocks_generators.2.2.1]
  funext i;fin_cases i <;> simp [changeFrame,rawReturn,mul_smul_comm,smul_mul,reflect_identities.1,←mul_assoc,
    changeFrame] <;> first
    | rw [show reflection*fibreShift*reflection= inverseShift from reflect_identities.2.1]
    | rw [show reflection*inverseShift*reflection=fibreShift from reflect_identities.2.2.1]

/-- The magnetic A and B transitions each interchange the first two
eigenlines up to diagonal phases. Two such transitions are diagonal. -/
def magneticReflection : M := !![0,1,0;-1,0,0;0,0,1]

theorem magnetic_glide_pair (a b c d : Fin 3→ℂ) :
    ∃ e : Fin 3→ℂ,(diagonal a*magneticReflection*diagonal b)*(diagonal c*magneticReflection*diagonal d)=diagonal e := by
  refine ⟨![-(a 0*b 1*c 1*d 0),-(a 1*b 0*c 0*d 1),a 2*b 2*c 2*d 2],?_⟩
  ext i j;fin_cases i <;> fin_cases j <;> simp [magneticReflection,Matrix.mul_apply,Matrix.vecMul,dotProduct,
    Fin.sum_univ_succ,Matrix.diagonal_apply] <;> ring

end OM5.BundleMapping
