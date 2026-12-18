module
public import OM5.BundleFrameGroup
public import OM5.BundleExceptionalTransportFaces

/-! The Hermitian Chern--Simons three-form, including dA, evaluated
in the explicitly periodic gauge inside the unitary cubic stabilizer. -/
@[expose] public noncomputable section
namespace OM5.BundleGaugeCS
open BundleFrame BundleProjector Matrix
open BundleFrame.Exceptional
open scoped Matrix
variable {N : Type*} [Fintype N] [DecidableEq N]

def compose (g f : Transport N) : Transport N where
  val p := g.val p*f.val p
  inv p := f.inv p*g.inv p
  smooth := g.smooth.smulMat f.smooth
  smoothInv := f.smoothInv.smulMat g.smoothInv
  mulInv p := by rw [mul_assoc,←mul_assoc (f.val p),f.mulInv,one_mul,g.mulInv]
  invMul p := by rw [mul_assoc,←mul_assoc (g.inv p),g.invMul,one_mul,f.invMul]

def potential (g : Transport N) (i : Fin 3) (p : Cube) := (-Complex.I) • R g i p

theorem flat (g : Transport N) (i j : Fin 3) (p : Cube) :
    D i (potential g j) p-D j (potential g i) p=Complex.I • comm (potential g i p) (potential g j p) := by
  have c (i j : Fin 3) : D i (potential g j) p= (-Complex.I) • D i (R g j) p := by
    ext a b
    change fderiv ℝ (fun x=> (-Complex.I)*(R g j x a b)) p (e i)=_
    rw [fderiv_const_mul (((smooth_R g j) a b).differentiable (by norm_num) p)]
    rfl
  rw [c,c,←smul_sub,maurer_cartan]
  simp only [potential,BundleFrame.comm,Matrix.smul_mul,Matrix.mul_smul,smul_smul,←smul_sub]
  rw [neg_mul_neg,←sq,Complex.I_sq,mul_neg,mul_one]

/-- The cyclic component of Tr(A ∧ dA − 2i A³/3). -/
def component (g : Transport N) (p : Cube) (i j k : Fin 3) :=
  (potential g i p*(D j (potential g k) p-D k (potential g j) p-
    (2*Complex.I/3) • comm (potential g j p) (potential g k p))).trace

theorem component_value (g : Transport N) (p : Cube) (i j k : Fin 3) :
    component g p i j k= -(1/3:ℂ)*tr3 (R g i p) (R g j p) (R g k p) := by
  rw [component,flat,←sub_smul]
  simp only [potential,tr3,BundleFrame.comm,Matrix.smul_mul,Matrix.mul_smul,smul_smul,←smul_sub,Matrix.trace_smul,smul_eq_mul]
  ring_nf
  simp only [Complex.I_sq,neg_one_mul,neg_mul,Complex.I_pow_four,one_mul]

theorem cyclic (a b c : Mat N) : tr3 a b c=tr3 c a b := by
  unfold tr3 BundleFrame.comm
  simp only [mul_sub,trace_sub,←mul_assoc]
  rw [trace_mul_cycle a b c,trace_mul_cycle a c b,trace_mul_cycle b a c]

def V := compose (torusPath BundleCubicWeights.X BundleCubicWeights.Y) fullTransport

def density (p : Cube) : ℂ := (1/(48*(Real.pi:ℂ)^2))*
  (component V p 0 1 2+component V p 1 2 0+component V p 2 0 1)

theorem periodic (i j : Fin 3) (p : Cube) :
    potential V j (Function.update p i 1)=potential V j (Function.update p i 0) :=
  congrArg (fun m=> (-Complex.I) • m) (periodic27 i j p)

theorem cubic_model : integral density= -(1/3:ℂ) := by
  have pt (p : Cube) : density p = (-(1:ℂ)/(48*(Real.pi:ℂ)^2))*
      changed (torusPath BundleCubicWeights.X BundleCubicWeights.Y) fullTransport p := by
    rw [density,component_value,component_value,component_value,cyclic (R V 0 p),
      cyclic (R V 1 p),cyclic (R V 0 p)]
    change _=_*tr3 (R V 2 p) (R V 0 p) (R V 1 p)
    ring
  unfold integral
  simp_rw [pt,intervalIntegral.integral_const_mul]
  simpa only [neg_div,integral] using normalized_periodic27

end OM5.BundleGaugeCS
