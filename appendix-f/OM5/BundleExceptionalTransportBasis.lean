module
public import OM5.BundleFrameCubic

/-! The joint Weyl transform on the matrix coordinates and finite Fourier
transform on the three matrix slots are a genuine full 27-dimensional basis. -/
@[expose] public noncomputable section
namespace OM5.BundleFrame.Exceptional
open Matrix Weyl Cubic BundleProjector PhysicalWall
open scoped Matrix Kronecker
set_option backward.isDefEq.respectTransparency false

def fourier : Mat I₃ := fun a b=>χ (a*b)
def inverseFourier : Mat I₃ := fun a b=>χ (-(a*b))/3

theorem fourier_inverse : inverseFourier*fourier=1 ∧ fourier*inverseFourier=1 := by
  suffices h : inverseFourier*fourier=1 from ⟨h,mul_eq_one_comm.mp h⟩
  ext a b
  have row (j : I₃) : inverseFourier a j*fourier j b=χ ((b-a)*j)/3 := by
    rw [inverseFourier,fourier,div_mul_eq_mul_div,←character_add]
    rw [show -(a*j)+j*b=(b-a)*j from (by decide +revert : ∀ a b j : Fin 3, -(a*j)+j*b=(b-a)*j) a b j]
  rw [Matrix.mul_apply];simp_rw [row]
  rw [←Finset.sum_div,character_sum]
  by_cases h : a=b <;> simp [h,Matrix.one_apply,sub_eq_zero,Ne.symm]

def F : Mat Index := basis ⊗ₖ fourier
def Fi : Mat Index := dual ⊗ₖ inverseFourier

theorem inverse : Fi*F=1 ∧ F*Fi=1 := by
  simp only [F,Fi,←Matrix.mul_kronecker_mul,basis_inverse.1,basis_inverse.2,
    fourier_inverse.1,fourier_inverse.2,Matrix.one_kronecker_one,and_self]

theorem synthesis (x : Index→ℂ) (k : Index) :
    (F *ᵥ x) k = synth x k.2 k.1.1 k.1.2 := by
  simp [Matrix.mulVec,dotProduct,F,synth,E,W,Finset.sum_apply,Matrix.sum_apply,
    Matrix.kroneckerMap_apply,fourier,Pi.smul_apply,Matrix.smul_apply,smul_eq_mul]
  apply Finset.sum_congr rfl; intro a _;ring

theorem analysis_synthesis (x : Index→ℂ) : Fi *ᵥ (fun k : Index=>synth x k.2 k.1.1 k.1.2)=x := by
  have e : (fun k : Index=>synth x k.2 k.1.1 k.1.2)=F *ᵥ x := funext fun k=>(synthesis x k).symm
  rw [e,Matrix.mulVec_mulVec,inverse.1,Matrix.one_mulVec]

theorem synthesis_analysis (v : Trip) (s a b : I₃) :
    synth (Fi *ᵥ fun k : Index=>v k.2 k.1.1 k.1.2) s a b=v s a b := by
  rw [←synthesis _ ((a,b),s),Matrix.mulVec_mulVec,inverse.2,Matrix.one_mulVec]

theorem star_character (i : I₃) : star (χ i)=χ (-i) := by
  have r:=BundleHolonomy.zeta_root.pow_eq_one
  have z : star zeta=zeta^2 := by
    calc _=zeta^3*star zeta := by rw [r,one_mul]
         _=zeta^2*(zeta*star zeta) := by ring
         _=_ := by rw [BundleHolonomy.unitz,mul_one]
  fin_cases i <;> norm_num [χ,z,star_pow] <;> linear_combination zeta*r

theorem scaled_adjoint : Fᴴ=(9:ℂ) • Fi := by
  ext ⟨⟨a,b⟩,t⟩ ⟨⟨i,j⟩,s⟩
  by_cases eq : i-j=a <;> simp [F,Fi,fourier,inverseFourier,Matrix.conjTranspose_apply,
    Matrix.kroneckerMap_apply,basis,dual,eq,star_character,neg_mul,mul_comm s t] <;> ring

theorem gram : Fᴴ*F=(9:ℂ) • (1:Mat Index) := by rw [scaled_adjoint,Matrix.smul_mul,inverse.1]

def adapt (a : Mat Index) := Fi*a*F

theorem adapt_mul (a b : Mat Index) : adapt a*adapt b=adapt (a*b) := by
  unfold adapt
  calc _=Fi*a*(F*Fi)*b*F := by simp only [mul_assoc]
       _=_ := by rw [inverse.2,mul_one];simp [mul_assoc]

theorem adapt_one : adapt 1=1 := by rw [adapt,mul_one,inverse.1]
theorem adapt_sub (a b : Mat Index) : adapt (a-b)=adapt a-adapt b := by simp [adapt,mul_sub,sub_mul]
theorem adapt_tr (a : Mat Index) : (adapt a).trace=a.trace := by rw [adapt,trace_mul_cycle,inverse.2,one_mul]
theorem adapt_tr3 (a b c : Mat Index) : tr3 (adapt a) (adapt b) (adapt c)=tr3 a b c := by
  simp only [tr3,comm,adapt_mul,←adapt_sub,adapt_tr]

end OM5.BundleFrame.Exceptional
