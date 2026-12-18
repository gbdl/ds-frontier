module
public import OM5.BundleFrameWeyl

/-! The actual first-factor transport on a bifundamental block. Its
ordinary trace is three times the fundamental trace, including after
changing to an explicit periodic ambient frame. -/
@[expose] public noncomputable section
namespace OM5.BundleFrame.Weyl
open Matrix BundleProjector PhysicalWall
open scoped Matrix Kronecker
set_option backward.isDefEq.respectTransparency false

def lifted (a : Mat I₃) : Mat I₉ := a ⊗ₖ (1:Mat I₃)
def adapted (a : Mat I₃) : Mat I₉ := dual*lifted a*basis

theorem lifted_mul (a b : Mat I₃) : lifted a*lifted b=lifted (a*b) := by
  simp only [lifted,←Matrix.mul_kronecker_mul,one_mul]

theorem conjugate_mul (a b : Mat I₉) :
    (dual*a*basis)*(dual*b*basis)=dual*(a*b)*basis := by
  calc _=dual*a*(basis*dual)*b*basis := by simp only [mul_assoc]
       _=_ := by rw [basis_inverse.2,mul_one];simp [mul_assoc]

theorem adapted_mul (a b : Mat I₃) : adapted a*adapted b=adapted (a*b) := by
  rw [adapted,adapted,conjugate_mul,lifted_mul];rfl

theorem adapted_one : adapted 1=1 := by simp only [adapted,lifted,Matrix.one_kronecker_one,mul_one,basis_inverse.1]

theorem adapted_sub (a b : Mat I₃) : adapted (a-b)=adapted a-adapted b := by
  have h : lifted (a-b)=lifted a-lifted b := by
    ext i j;change ((a i.1 j.1-b i.1 j.1)*_) = _ - _
    exact sub_mul _ _ _
  simp only [adapted,h,mul_sub,sub_mul]

theorem adapted_trace (a : Mat I₃) : (adapted a).trace=3*a.trace := by
  rw [adapted,trace_mul_cycle,basis_inverse.2,one_mul,lifted,Matrix.trace_kronecker]
  simp [mul_comm]

theorem adapted_cubic (a b c : Mat I₃) : tr3 (adapted a) (adapted b) (adapted c)=3*tr3 a b c := by
  unfold tr3 comm; rw [adapted_mul,adapted_mul,←adapted_sub,adapted_mul,adapted_trace]

theorem adapted_reg {k : ℕ} {f : Cube→Mat I₃} (h : Reg k f) : Reg k (fun p=>adapted (f p)) := by
  have l : Reg k (fun p=>lifted (f p)) := fun a b=>(h a.1 b.1).mul contDiff_const
  exact (Reg.smulMat (A:=fun _=> dual) (fun _ _=>contDiff_const) l).smulMat (B:=fun _=>basis) (fun _ _=>contDiff_const)

theorem D_adapted {f : Cube→Mat I₃} (h : Reg 1 f) (i : Fin 3) (p : Cube) :
    D i (fun x=>adapted (f x)) p=adapted (D i f p) := by
  have l : Reg 1 (fun p=>lifted (f p)) := fun a b=>(h a.1 b.1).mul contDiff_const
  have c (J : Mat I₉) : Reg 1 (fun _=>J) := fun _ _=>contDiff_const
  have z (J : Mat I₉) : D i (fun _=>J) p=0 := by ext;simp [D,diff]
  have d : D i (fun p=>lifted (f p)) p=lifted (D i f p) := by
    ext a b;change fderiv ℝ (fun x=>f x a.1 b.1*(1:Mat I₃) a.2 b.2) p (e i)=_
    rw [fderiv_mul_const ((h a.1 b.1).differentiable (by norm_num) p)]
    simp [D,diff,lifted,Matrix.kroneckerMap_apply,mul_comm]
  unfold adapted
  rw [product ((c dual).smulMat l) (c basis),product (c dual) l,z,z,d,mul_zero,zero_mul,add_zero,zero_add]

def transport : Transport I₉ where
  val x := adapted (q x)
  inv x := adapted (qi x)
  smooth := adapted_reg (wall_transport_smooth 2)
  smoothInv := adapted_reg (wall_inverse_smooth 1)
  mulInv x := by rw [adapted_mul,show q x*qi x=1 from (transport_inverse ..).2,adapted_one]
  invMul x := by rw [adapted_mul,show qi x*q x=1 from (transport_inverse ..).1,adapted_one]

theorem R_adapted (i : Fin 3) (p : Cube) : R transport i p=adapted (-coeff i p) := by
  change D i (fun x=>adapted (q x)) p*adapted (qi p)=adapted (-coeff i p)
  rw [D_adapted (wall_transport_smooth 1),adapted_mul,coeff,neg_neg];rfl

end OM5.BundleFrame.Weyl
