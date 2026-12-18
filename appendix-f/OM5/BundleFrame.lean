module
public import OM5.BundleFrameCube

/-! The periodic-frame identity under explicit generator and face conditions.
The trace form works in any finite complex matrix representation. -/
@[expose] public noncomputable section
namespace OM5.BundleFrame
open Matrix
open BundleProjector (Cube)
set_option backward.isDefEq.respectTransparency false
variable {N : Type*} [Fintype N] [DecidableEq N]

def cubic (g : Transport N) (p : Cube) := tr3 (R g 2 p) (R g 0 p) (R g 1 p)
def changed (g f : Transport N) (p : Cube) := tr3 (productR g f 2 p) (productR g f 0 p) (productR g f 1 p)

private theorem cubic_cont (f : Transport N) : Continuous (cubic f) := by
  have x := smooth_R f 0
  have y := smooth_R f 1
  have z := smooth_R f 2
  have m : Reg 1 (fun p=>comm (R f 0 p) (R f 1 p)) := fun a b=>
    ((x.smulMat y) a b).sub ((y.smulMat x) a b)
  have t := z.smulMat m
  exact (ContDiff.sum (s:=Finset.univ) (fun j _=> t j j)).continuous

private theorem integral_sub {f g : Cube→ℂ} (hf : Continuous f) (hg : Continuous g) :
    integral (fun p=>f p-g p)=integral f-integral g := by
  simp_rw [sub_eq_add_neg]
  rw [integral_add (g:=fun p=> -g p) hf hg.neg,integral_neg]

/-- Hypotheses only specify face matrices, their action on the two frames,
and the three logarithms of g. No integral or Chern–Simons value is supplied. -/
structure FrameData (g f : Transport N) where
  logs : Fin 3→Mat N
  edge : Fin 3→Mat N
  zeroSigma : logs 2=0
  commonTorus : logs 0*logs 1=logs 1*logs 0
  leftLog : ∀ i p,L g i p=logs i
  edgeComm : ∀ i j,logs j*edge i=edge i*logs j
  intertwine : ∀ i j (p : Cube),
    R f j (Function.update p i 1)*edge i=edge i*R f j (Function.update p i 0)
  undo : ∀ i (p : Cube),g.val (Function.update p i 1)*edge i=g.val (Function.update p i 0)

private theorem undo_inv {g f : Transport N} (a : FrameData g f) (i : Fin 3) (p : Cube) :
    a.edge i*g.inv (Function.update p i 0)=g.inv (Function.update p i 1) := by
  let p₁ := Function.update p i 1
  let p₀ := Function.update p i 0
  calc _=(g.inv p₁*g.val p₁)*a.edge i*g.inv p₀ := by rw [g.invMul,one_mul]
       _=g.inv p₁*(g.val p₁*a.edge i)*g.inv p₀ := by simp only [mul_assoc]
       _=g.inv p₁ := by rw [a.undo,mul_assoc,g.mulInv,mul_one]

theorem periodic_connection {g f : Transport N} (a : FrameData g f) (i j : Fin 3) (p : Cube) :
    productR g f j (Function.update p i 1)=productR g f j (Function.update p i 0) := by
  let p₁ := Function.update p i 1
  let p₀ := Function.update p i 0
  have h : (a.logs j+R f j p₁)*a.edge i=a.edge i*(a.logs j+R f j p₀) := by
    rw [add_mul,mul_add,a.edgeComm,a.intertwine]
  simp only [product_log,a.leftLog]
  rw [←undo_inv a i p,←mul_assoc, mul_assoc (g.val p₁) _ (a.edge i),h,←mul_assoc (g.val p₁),a.undo]

theorem mixed_faces {g f : Transport N} (a : FrameData g f) (i j k : Fin 3) :
    Faces i (primitive (a.logs j) (R f k)) := by
  intro p
  let p₁ := Function.update p i 1
  let p₀ := Function.update p i 0
  let I := g.inv p₀*g.val p₁
  have invE : a.edge i*I=1 := by
    change a.edge i*(g.inv p₀*g.val p₁)=_
    rw [←mul_assoc,undo_inv a i p,g.invMul]
  have xt : (a.logs j*R f k p₁)*a.edge i=a.edge i*(a.logs j*R f k p₀) := by
    rw [mul_assoc,a.intertwine,←mul_assoc,a.edgeComm,mul_assoc]
  have rev : I*a.edge i=1 := by
    change g.inv p₀*g.val p₁*a.edge i=_
    rw [mul_assoc,a.undo,g.invMul]
  change (a.logs j*R f k p₁).trace=(a.logs j*R f k p₀).trace
  calc _=((a.logs j*R f k p₁)*a.edge i*I).trace := by rw [mul_assoc _ (a.edge i),invE,mul_one]
       _=(a.logs j*R f k p₀).trace := by rw [xt,trace_mul_cycle,rev,one_mul]

/-- The same ordinary integral in the periodic frame and on the cut cube,
with the exact mixed terms and their boundary integrals accounted for. -/
theorem periodic_integral {g f : Transport N} (a : FrameData g f) :
    integral (changed g f)=integral (cubic f) := by
  let m (j k : Fin 3) := primitive (a.logs j) (R f k)
  have cm (j k : Fin 3) : ContDiff ℝ 1 (m j k) := primitive_reg (smooth_R f k) _
  have dz (i j k : Fin 3) : integral (diff i (m j k))=0 :=
    derivative_integral (cm j k) i (mixed_faces a i j k)
  have h : changed g f = fun p=>cubic f p +
      (diff 1 (m 0 2) p-diff 2 (m 0 1) p) + (diff 2 (m 1 0) p-diff 0 (m 1 2) p) := by
    funext p
    exact polyakov_wiegmann g f _ _ p (a.leftLog 0 p) (a.leftLog 1 p) ((a.leftLog 2 p).trans a.zeroSigma) a.commonTorus
  have c (i j k : Fin 3) := diff_cont (cm j k) i
  rw [h,integral_add (f:=fun p=>cubic f p+(diff 1 (m 0 2) p-diff 2 (m 0 1) p))
    (g:=fun p=>diff 2 (m 1 0) p-diff 0 (m 1 2) p) ((cubic_cont f).add ((c 1 0 2).sub (c 2 0 1))) ((c 2 1 0).sub (c 0 1 2)),
    integral_add (g:=fun p=>diff 1 (m 0 2) p-diff 2 (m 0 1) p) (cubic_cont f) ((c 1 0 2).sub (c 2 0 1)),
    integral_sub (c 1 0 2) (c 2 0 1),integral_sub (c 2 1 0) (c 0 1 2)]
  simp only [dz,sub_self,add_zero]

end OM5.BundleFrame
