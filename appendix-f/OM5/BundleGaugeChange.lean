module
public import OM5.BundleGaugeCS

/-! Product formula for the integrated three-form under a general periodic
change of frame. All derivatives are taken on the actual matrix maps. -/
@[expose] public noncomputable section
namespace OM5.BundleGaugeChange
open Matrix BundleFrame BundleGaugeCS
open BundleProjector (Cube e)
open scoped Matrix
variable {N : Type*} [Fintype N] [DecidableEq N]
set_option backward.isDefEq.respectTransparency false

private def transposed (g : Transport N) : Transport N where
  val p := (g.val p)ᵀ
  inv p := (g.inv p)ᵀ
  smooth a b := g.smooth b a
  smoothInv a b := g.smoothInv b a
  mulInv p := by rw [←transpose_mul,g.invMul,transpose_one]
  invMul p := by rw [←transpose_mul,g.mulInv,transpose_one]

private theorem transposed_log (g : Transport N) (i : Fin 3) (p : Cube) :
    R (transposed g) i p=(L g i p)ᵀ := by
  rw [L,transpose_mul];rfl

theorem left_maurer_cartan (g : Transport N) (i j : Fin 3) (p : Cube) :
    D j (L g i) p-D i (L g j) p=BundleFrame.comm (L g i p) (L g j p) := by
  have h := congrArg Matrix.transpose (maurer_cartan (transposed g) j i p)
  have tr (l : Fin 3) : R (transposed g) l=fun x=>(L g l x)ᵀ := funext (transposed_log g l)
  simp only [tr,BundleFrame.comm,transpose_sub,transpose_mul,transpose_transpose] at h
  exact h

theorem smooth_L (g : Transport N) (i : Fin 3) : Reg 1 (L g i) :=
  g.smoothInv.smulMat (g.smooth.differ i)

def pair (g f : Transport N) (j k : Fin 3) (p : Cube) := (L g j p*R f k p).trace

private theorem pair_reg (g f : Transport N) (j k : Fin 3) : ContDiff ℝ 1 (pair g f j k) :=
  ContDiff.sum (s:=Finset.univ) (fun n _=>((smooth_L g j).smulMat (smooth_R f k)) n n)

private theorem pair_diff (g f : Transport N) (i j k : Fin 3) (p : Cube) :
    diff i (pair g f j k) p =
    (D i (L g j) p*R f k p).trace + (L g j p*D i (R f k) p).trace := by
  let A := fun x=> L g j x*R f k x
  have reg : Reg 1 A := (smooth_L g j).smulMat (smooth_R f k)
  have h : diff i (pair g f j k) p=(D i A p).trace := by
    change fderiv ℝ (fun x=>∑n,A x n n) p (e i)=_
    rw [fderiv_fun_sum (u:=Finset.univ) (fun n _=>(reg n n).differentiable (by norm_num) p)]
    simp only [_root_.sum_apply,Matrix.trace,Matrix.diag_apply,D,diff]
  rw [h,show D i A p=_ from product (smooth_L g j) (smooth_R f k) i p,trace_add]

private theorem add_triples (x y z a b c : Mat N) :
    tr3 (z+c) (x+a) (y+b)=tr3 z x y+tr3 c a b+
    (tr3 c x y+tr3 a y z+tr3 b z x)+(tr3 z a b+tr3 x b c+tr3 y c a) := by
  rw [cyclic a y z,←cyclic z x b,cyclic x b c,←cyclic c a y]
  simp [tr3,BundleFrame.comm,add_mul,mul_add,mul_sub,trace_sub,trace_add]; abel

/-- The cyclic mixed derivatives before integration. -/
def boundaryTerm (g f : Transport N) (i j k : Fin 3) (p : Cube) :=
  diff i (pair g f k j) p-diff i (pair g f j k) p

theorem pointwise (g f : Transport N) (p : Cube) :
    cubic (compose g f) p=cubic g p+cubic f p+
      boundaryTerm g f 0 1 2 p+boundaryTerm g f 1 2 0 p+boundaryTerm g f 2 0 1 p := by
  have left (i j k : Fin 3) :
      (D j (L g i) p*R f k p).trace-(D i (L g j) p*R f k p).trace=tr3 (R f k p) (L g i p) (L g j p) := by
    rw [←trace_sub,←sub_mul,left_maurer_cartan,trace_mul_comm];rfl
  have right (i j k : Fin 3) :
      (L g i p*D j (R f k) p).trace-(L g i p*D k (R f j) p).trace=tr3 (L g i p) (R f j p) (R f k p) := by
    rw [←trace_sub,←mul_sub,maurer_cartan];rfl
  have pure (i : Fin 3) : R g i p=g.val p*L g i p*g.inv p := by
    simp only [R,L,←mul_assoc,g.mulInv,one_mul]
  change changed g f p=_
  simp only [changed,product_log,tr3_conjugate,cubic,add_triples,boundaryTerm,pair_diff]
  conv_rhs => rw [pure 0,pure 1,pure 2,tr3_conjugate]
  linear_combination -(left 0 1 2)-(left 1 2 0)-(left 2 0 1)-
    (right 2 0 1)-(right 0 1 2)-(right 1 2 0)

def Periodic (g : Transport N) := ∀i : Fin 3, ∀p : Cube, g.val (p+e i)=g.val p
def Matching (A : Fin 3→Cube→Mat N) := ∀i j (p : Cube), A j (Function.update p i 1)=A j (Function.update p i 0)

theorem matching_left {g : Transport N} (h : Periodic g) : Matching (L g) := by
  intro i j p
  have translate (x : Cube) : g.inv (x+e i)=g.inv x := by
    calc _=g.inv (x+e i)*(g.val x*g.inv x) := by rw [g.mulInv,mul_one]
         _=g.inv x := by rw [←mul_assoc,←h i x,g.invMul,one_mul]
  have dj (x : Cube) : D j g.val (x+e i)=D j g.val x := by
    ext a b
    apply congrArg (fun m : Cube →L[ℝ] ℂ=>m (e j))
    calc _=fderiv ℝ (fun x=>g.val (x+e i) a b) x := (fderiv_comp_add_right ..).symm
         _=_ := by simp_rw [h i]
  have shift : Function.update p i 1=Function.update p i 0+e i := by
    funext k;by_cases eq : k=i
    · subst k;simp [e]
    · simp [e,Function.update_of_ne eq,Pi.single_eq_of_ne eq]
  unfold L
  rw [shift,translate,dj]

theorem cubic_continuous (f : Transport N) : Continuous (cubic f) := by
  have sm (j k : Fin 3) := (smooth_R f j).smulMat (smooth_R f k)
  have reg : Reg 1 (fun p=>BundleFrame.comm (R f 0 p) (R f 1 p)) := fun a b=>(sm 0 1 a b).sub (sm 1 0 a b)
  exact (ContDiff.sum (s:=Finset.univ) (fun n _=>((smooth_R f 2).smulMat reg) n n)).continuous

private theorem boundary_zero {g f : Transport N} (hg : Matching (L g)) (hf : Matching (R f))
    (i j k : Fin 3) : integral (boundaryTerm g f i j k)=0 := by
  have faces (j k : Fin 3) : Faces i (pair g f j k) := fun p=>by simp only [pair,hg i j p,hf i k p]
  unfold boundaryTerm
  simp_rw [sub_eq_add_neg]
  rw [integral_add (f:=diff i (pair g f k j)) (g:=fun p=> -diff i (pair g f j k) p) (diff_cont (pair_reg ..) _) (diff_cont (pair_reg ..) _).neg,integral_neg,
    derivative_integral (pair_reg ..) i (faces k j),derivative_integral (pair_reg ..) i (faces j k),neg_zero,add_zero]

/-- The mixed terms integrate to zero for any periodic gauge transformation
and any flat transport with periodic connection coefficients. -/
theorem integrated {g f : Transport N} (hg : Matching (L g)) (hf : Matching (R f)) :
    integral (cubic (compose g f))=integral (cubic g)+integral (cubic f) := by
  have b (i j k : Fin 3) : Continuous (boundaryTerm g f i j k) :=
    (diff_cont (pair_reg g f k j) i).sub (diff_cont (pair_reg g f j k) i)
  simp_rw [funext (pointwise g f)]
  rw [integral_add (f:=fun p=>cubic g p+cubic f p+boundaryTerm g f 0 1 2 p+boundaryTerm g f 1 2 0 p) (g:=boundaryTerm g f 2 0 1) ((((cubic_continuous g).add (cubic_continuous f)).add (b 0 1 2)).add (b 1 2 0)) (b 2 0 1),
    integral_add (f:=fun p=>cubic g p+cubic f p+boundaryTerm g f 0 1 2 p) (g:=boundaryTerm g f 1 2 0) (((cubic_continuous g).add (cubic_continuous f)).add (b 0 1 2)) (b 1 2 0),
    integral_add (f:=fun p=>cubic g p+cubic f p) (g:=boundaryTerm g f 0 1 2) ((cubic_continuous g).add (cubic_continuous f)) (b 0 1 2),
    integral_add (cubic_continuous g) (cubic_continuous f)]
  simp only [boundary_zero hg hf,add_zero]

/-- The trace normalization for the wall's 27-dimensional representation. -/
def cs (f : Transport N) : ℂ := (-1/(48*(Real.pi:ℂ)^2))*integral (cubic f)

theorem wall_gauge_change (g : Transport BundleFrame.Cubic.Index) (hg : Periodic g) :
    cs (compose g V)=cs g-(1/3:ℂ) := by
  have matchV : Matching (R V) := BundleFrame.Exceptional.periodic27
  have original : cs V= -(1/3:ℂ) := by
    change (-(1:ℂ)/(48*(Real.pi:ℂ)^2))*integral
      (changed (torusPath BundleCubicWeights.X BundleCubicWeights.Y) BundleFrame.Exceptional.fullTransport)=_
    simpa only [neg_div] using BundleFrame.Exceptional.normalized_periodic27
  rw [cs,integrated (matching_left hg) matchV,mul_add]
  change cs g+cs V=_
  rw [original,sub_eq_add_neg]

end OM5.BundleGaugeChange
