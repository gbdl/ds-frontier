module
public import OM5.BundleExceptionalTransportBasis
public import Mathlib.Analysis.Calculus.FDeriv.Star

/-! On the first, middle and last matrix slots the active SU(3) acts
by left multiplication, the identity, and the complex conjugate defining
representation on its right index. Both active blocks are retained. -/
@[expose] public noncomputable section
namespace OM5.BundleFrame.Exceptional
open Matrix Weyl Cubic BundleProjector PhysicalWall
open scoped Matrix Kronecker
set_option backward.isDefEq.respectTransparency false

def conjugate (A : Mat I₃) := A.map (starRingEnd ℂ)
def slots (A : Mat I₃) (B : Mat I₉) : I₃→Mat I₉ :=
  ![lifted A,B,(1:Mat I₃) ⊗ₖ conjugate A]
def physical (A : Mat I₃) (B : Mat I₉) : Mat Index := blockDiagonal (slots A B)

theorem physical_mul (A C : Mat I₃) (B E : Mat I₉) :
    physical A B*physical C E=physical (A*C) (B*E) := by
  unfold physical
  rw [←blockDiagonal_mul]
  congr 1;funext i;fin_cases i <;> simp [slots,lifted_mul,conjugate,Matrix.map_mul,←mul_kronecker_mul]

theorem physical_one : physical 1 1=1 := by
  have h : slots 1 1=1 := by funext i;fin_cases i <;> simp [slots,lifted,conjugate,Matrix.map_one]
  rw [physical,h,blockDiagonal_one]

theorem physical_sub (A C : Mat I₃) (B E : Mat I₉) :
    physical A B-physical C E=physical (A-C) (B-E) := by
  unfold physical;rw [←blockDiagonal_sub]
  congr 1;funext i;fin_cases i <;> ext a b <;>
    simp [slots,lifted,conjugate,Matrix.kroneckerMap_apply,sub_mul,mul_sub]

theorem trace_physical (A : Mat I₃) (B : Mat I₉) :
    (physical A B).trace=3*A.trace+B.trace+3*star A.trace := by
  have h : (conjugate A).trace=star A.trace := by simp [conjugate,Matrix.trace,map_sum]
  simp [physical,Matrix.trace_blockDiagonal,slots,lifted,Matrix.trace_kronecker,Fin.sum_univ_succ,h];ring

theorem tr3_physical (A B C : Mat I₃) :
    tr3 (physical A 0) (physical B 0) (physical C 0)=3*tr3 A B C+3*star (tr3 A B C) := by
  simp only [tr3,comm,physical_mul,physical_sub,zero_mul,sub_zero,trace_physical,trace_zero,add_zero]

theorem tr3_real (A B C : Mat I₃) (hA : Aᴴ= -A) (hB : Bᴴ= -B) (hC : Cᴴ= -C) :
    star (tr3 A B C)=tr3 A B C := by
  unfold tr3 comm
  rw [←Matrix.trace_conjTranspose,Matrix.conjTranspose_mul,Matrix.conjTranspose_sub,
    Matrix.conjTranspose_mul,Matrix.conjTranspose_mul,hA,hB,hC,neg_mul_neg,neg_mul_neg,mul_neg,
    sub_mul,mul_sub,trace_sub,trace_neg,trace_sub,Matrix.trace_mul_comm (C*B) A,Matrix.trace_mul_comm (B*C) A]
  abel

def liftToFrame (A : Mat I₃) (B : Mat I₉) := adapt (physical A B)

theorem physical_reg {k : ℕ} {f : Cube→Mat I₃} (hf : Reg k f) (M : Mat I₉) :
    Reg k (fun x=>physical (f x) M) := by
  intro a b
  by_cases h : a.2=b.2
  · simp only [physical,blockDiagonal_apply,h,ite_true]
    generalize b.2=s
    fin_cases s
    · exact (hf a.1.1 b.1.1).mul contDiff_const
    · exact contDiff_const
    · exact contDiff_const.mul (Complex.conjCLE.contDiff.comp (hf a.1.2 b.1.2))
  · simp [physical,blockDiagonal_apply,h,contDiff_const]

theorem inFrame_reg {k : ℕ} {f : Cube→Mat I₃} (hf : Reg k f) (M : Mat I₉) :
    Reg k (fun x=>liftToFrame (f x) M) :=
  (Reg.smulMat (A:=fun _=>Fi) (fun _ _=>contDiff_const) (physical_reg hf M)).smulMat (B:=fun _=>F)
    (fun _ _=>contDiff_const)

theorem D_physical {f : Cube→Mat I₃} (hf : Reg 1 f) (M : Mat I₉) (i : Fin 3) (p : Cube) :
    D i (fun x=>physical (f x) M) p=physical (D i f p) 0 := by
  ext a b
  by_cases h : a.2=b.2
  · simp only [D,diff,physical,blockDiagonal_apply,h,ite_true]
    generalize b.2=s
    fin_cases s
    · change fderiv ℝ (fun x=>f x a.1.1 b.1.1*(1:Mat I₃) a.1.2 b.1.2) p (e i)=_
      rw [fderiv_mul_const ((hf _ _).differentiable (by norm_num) p)]
      simp [D,diff,slots,lifted,Matrix.kroneckerMap_apply,mul_comm]
    · simp [slots]
    · change fderiv ℝ (fun x=>(1:Mat I₃) a.1.1 b.1.1*star (f x a.1.2 b.1.2)) p (e i)=_
      have ds : DifferentiableAt ℝ (fun x=>star (f x a.1.2 b.1.2)) p :=
        ((hf a.1.2 b.1.2).differentiable (by norm_num) p).star
      rw [fderiv_const_mul ds,fderiv_star]
      simp [D,diff,slots,conjugate,Matrix.kroneckerMap_apply]
  · simp [D,diff,physical,blockDiagonal_apply,h]

theorem D_inFrame {f : Cube→Mat I₃} (hf : Reg 1 f) (M : Mat I₉) (i : Fin 3) (p : Cube) :
    D i (fun x=>liftToFrame (f x) M) p=liftToFrame (D i f p) 0 := by
  have c (A : Mat Index) : Reg 1 (fun _=>A) := fun _ _=>contDiff_const
  have z (A : Mat Index) : D i (fun _=>A) p=0 := by ext;simp [D,diff]
  unfold liftToFrame adapt
  rw [product ((c Fi).smulMat (physical_reg hf M)) (c F),product (c Fi) (physical_reg hf M),
    z,z,D_physical hf,mul_zero,zero_mul,zero_add,add_zero]

def fullTransport : Transport Index where
  val p := liftToFrame (q p) 1
  inv p := liftToFrame (qi p) 1
  smooth := inFrame_reg (wall_transport_smooth 2) 1
  smoothInv := inFrame_reg (wall_inverse_smooth 1) 1
  mulInv p := by rw [liftToFrame,liftToFrame,adapt_mul,physical_mul,show q p*qi p=1 from (transport_inverse ..).2,
    one_mul,physical_one,adapt_one]
  invMul p := by rw [liftToFrame,liftToFrame,adapt_mul,physical_mul,show qi p*q p=1 from (transport_inverse ..).1,
    one_mul,physical_one,adapt_one]

theorem full_log (i : Fin 3) (p : Cube) : R fullTransport i p=liftToFrame (-coeff i p) 0 := by
  change D i (fun x=>liftToFrame (q x) 1) p*liftToFrame (qi p) 1=_
  rw [D_inFrame (wall_transport_smooth 1),liftToFrame,liftToFrame,adapt_mul,physical_mul,zero_mul,coeff,neg_neg]
  rfl

theorem full_cubic (p : Cube) : cubic fullTransport p=2*cubic Weyl.transport p := by
  have skew (i : Fin 3) : (-coeff i p)ᴴ= -(-coeff i p) := by rw [Matrix.conjTranspose_neg,(coeff_lie i p).1]
  unfold cubic
  simp only [full_log,liftToFrame,adapt_tr3,tr3_physical,tr3_real _ _ _ (skew 2) (skew 0) (skew 1),
    R_adapted,adapted_cubic]
  ring

end OM5.BundleFrame.Exceptional
