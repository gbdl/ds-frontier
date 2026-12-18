module
public import OM5.BundleProjectorGluing

/-! Coordinate Polyakov–Wiegmann identity for arbitrary finite matrices.
The differential operators act on the supplied smooth maps entry by entry. -/
@[expose] public noncomputable section
namespace OM5.BundleFrame
open Matrix
open BundleProjector (Cube e)
set_option backward.isDefEq.respectTransparency false
variable {N : Type*} [Fintype N] [DecidableEq N]
abbrev Mat (N : Type*) := Matrix N N ℂ

def diff (i : Fin 3) (f : Cube→ℂ) (p : Cube) := fderiv ℝ f p (e i)
def D (i : Fin 3) (A : Cube→Mat N) (p : Cube) : Mat N := fun a b=>diff i (fun x=>A x a b) p
def Reg (k : ℕ) (A : Cube→Mat N) := ∀ a b, ContDiff ℝ k fun x=>A x a b
theorem Reg.smulMat {k : ℕ} {A B : Cube→Mat N} (h : Reg k A) (v : Reg k B) :
    Reg k (fun p=>A p*B p) := fun a b=>ContDiff.sum (s:=Finset.univ) (fun j _=>(h a j).mul (v j b))
theorem Reg.differ {A : Cube→Mat N} (h : Reg 2 A) (i : Fin 3) : Reg 1 (D i A) := by
  intro a b
  have c : ContDiff ℝ 1 (fderiv ℝ (fun x=>A x a b)) := (h a b).fderiv_right (by norm_num)
  exact c.clm_apply contDiff_const

theorem product {A B : Cube→Mat N} (h : Reg 1 A) (k : Reg 1 B) (i : Fin 3) (p : Cube) :
    D i (fun x=>A x*B x) p=D i A p*B p+A p*D i B p := by
  ext a b
  have ha (j : N) := (h a j).differentiable (by norm_num) p
  have hb (j : N) := (k j b).differentiable (by norm_num) p
  simp only [D,diff,Matrix.mul_apply,Matrix.add_apply,
    fderiv_fun_sum (A:=fun j x=>A x a j*B x j b) (u:=Finset.univ) (fun j _=>(ha j).mul (hb j)),_root_.sum_apply]
  rw [←Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro j _
  simp only [fderiv_fun_mul (ha j) (hb j),_root_.add_apply,_root_.smul_apply,smul_eq_mul]
  ring

structure Transport (N : Type*) [Fintype N] [DecidableEq N] where
  val : Cube→Mat N
  inv : Cube→Mat N
  smooth : Reg 2 val
  smoothInv : Reg 1 inv
  mulInv : ∀ x,val x*inv x=1
  invMul : ∀ x,inv x*val x=1

theorem Transport.C1 (g : Transport N) : Reg 1 g.val := fun a b=>(g.smooth a b).of_le (by norm_num)

def R (g : Transport N) (i : Fin 3) (p : Cube) := D i g.val p*g.inv p
def L (g : Transport N) (i : Fin 3) (p : Cube) := g.inv p*D i g.val p

theorem smooth_R (g : Transport N) (i : Fin 3) : Reg 1 (R g i) := (g.smooth.differ i).smulMat g.smoothInv

private theorem mixed {A : Cube→Mat N} (h : Reg 2 A) (i j : Fin 3) (p : Cube) :
    D i (D j A) p=D j (D i A) p := by
  ext a b
  let f (x : Cube) := A x a b
  have cf : ContDiff ℝ 2 f := h a b
  have cd : DifferentiableAt ℝ (fderiv ℝ f) p := ((cf.fderiv_right (m:=1) (by norm_num)).differentiable (by norm_num)) p
  have ev (k l : Fin 3) : D k (D l A) p a b=fderiv ℝ (fderiv ℝ f) p (e k) (e l) := by
    change fderiv ℝ (fun x=>fderiv ℝ f x (e l)) p _=_
    rw [fderiv_clm_apply cd (differentiableAt_const _)];simp
  rw [ev,ev]
  exact cf.contDiffAt.isSymmSndFDerivAt (by norm_num) (e i) (e j)

private theorem D_inv (g : Transport N) (i : Fin 3) (p : Cube) :
    D i g.inv p= -(g.inv p*D i g.val p*g.inv p) := by
  have z := product g.C1 g.smoothInv i p
  simp_rw [g.mulInv] at z
  have zero : D i (fun _=>1 : Cube→Mat N) p=0 := by ext a b;simp [D,diff]
  rw [zero] at z
  have d := congrArg (fun X : Mat N=>g.inv p*X) z
  change g.inv p*0=g.inv p*(D i g.val p*g.inv p+g.val p*D i g.inv p) at d
  rw [mul_zero,mul_add,←mul_assoc,←mul_assoc,g.invMul,one_mul] at d
  exact eq_neg_of_add_eq_zero_right d.symm

def comm (A B : Mat N) := A*B-B*A
def tr3 (A B C : Mat N) := (A*comm B C).trace

theorem maurer_cartan (g : Transport N) (i j : Fin 3) (p : Cube) :
    D i (R g j) p-D j (R g i) p=comm (R g i p) (R g j p) := by
  unfold R comm
  rw [product (g.smooth.differ j) g.smoothInv,product (g.smooth.differ i) g.smoothInv,
    D_inv,D_inv,mixed g.smooth i j p]
  noncomm_ring

def productR (g f : Transport N) (i : Fin 3) (p : Cube) :=
  D i (fun x=>g.val x*f.val x) p*(f.inv p*g.inv p)

theorem product_log (g f : Transport N) (i : Fin 3) (p : Cube) :
    productR g f i p=g.val p*(L g i p+R f i p)*g.inv p := by
  unfold productR L R
  rw [product g.C1 f.C1,mul_add,add_mul,add_mul]
  simp only [mul_assoc,f.mulInv,mul_one,one_mul]
  rw [←mul_assoc (g.val p) (g.inv p),g.mulInv,one_mul,←mul_assoc (f.val p) (f.inv p),f.mulInv,one_mul]

private theorem tr3_cycle (A B C : Mat N) : tr3 A B C=tr3 C A B := by
  unfold tr3 comm
  simp only [mul_sub,trace_sub,←mul_assoc]
  rw [trace_mul_cycle A B C,trace_mul_cycle A C B,trace_mul_cycle B A C]

theorem tr3_conjugate (g : Transport N) (p : Cube) (a b c : Mat N) :
    tr3 (g.val p*a*g.inv p) (g.val p*b*g.inv p) (g.val p*c*g.inv p)=tr3 a b c := by
  have pair (x y : Mat N) : (g.val p*x*g.inv p)*(g.val p*y*g.inv p)=g.val p*(x*y)*g.inv p := by
    calc _=g.val p*x*(g.inv p*g.val p)*y*g.inv p := by simp only [mul_assoc]
         _=_ := by simp only [g.invMul,mul_one,mul_assoc]
  have tr (x : Mat N) : (g.val p*x*g.inv p).trace=x.trace := by rw [trace_mul_cycle,g.invMul,one_mul]
  simp only [tr3,comm,pair,mul_sub,trace_sub,tr]

theorem mixed_trace (a b c x y : Mat N) (xy : x*y=y*x) :
    tr3 c (x+a) (y+b)=tr3 c a b+tr3 x b c+tr3 y c a := by
  rw [tr3_cycle x b c]
  have h : tr3 y c a=tr3 c a y := (tr3_cycle c a y).symm
  rw [h]
  simp only [tr3,comm,add_mul,mul_add,mul_sub,trace_sub,trace_add,xy];abel

def primitive (z : Mat N) (A : Cube→Mat N) (p : Cube) := (z*A p).trace

theorem primitive_reg {A : Cube→Mat N} (ha : Reg 1 A) (z : Mat N) : ContDiff ℝ 1 (primitive z A) := by
  have h := (Reg.smulMat (A:=fun _=>z) (fun _ _=>contDiff_const) ha)
  exact ContDiff.sum (s:=Finset.univ) (fun j _=>h j j)

theorem primitive_diff {A : Cube→Mat N} (ha : Reg 1 A) (z : Mat N) (i : Fin 3) (p : Cube) :
    diff i (primitive z A) p=(z*D i A p).trace := by
  have h := (Reg.smulMat (A:=fun _=>z) (fun _ _=>contDiff_const) ha)
  have d (j : N) := (h j j).differentiable (by norm_num) p
  have constant : D i (fun _=>z) p=0 := by ext;simp [D,diff]
  calc _=(D i (fun x=>z*A x) p).trace := by
         change fderiv ℝ (fun x=>∑j,(z*A x) j j) p (e i)=_
         rw [fderiv_fun_sum (A:=fun j x=>(z*A x) j j) (u:=Finset.univ) (fun j _=>d j)]
         simp only [_root_.sum_apply,Matrix.trace,Matrix.diag_apply,D,diff]
       _=_ := by rw [product (A:=fun _=>z) (fun _ _=>contDiff_const) ha,constant,zero_mul,zero_add]

/-- The mixed cubic trace is an actual exterior derivative. X and Y are
the constant left logs of the change of frame g=K⁻¹. -/
theorem polyakov_wiegmann (g f : Transport N) (X Y : Mat N) (p : Cube)
    (u : L g 0 p=X) (v : L g 1 p=Y) (s : L g 2 p=0) (xy : X*Y=Y*X) :
    tr3 (productR g f 2 p) (productR g f 0 p) (productR g f 1 p)
      = tr3 (R f 2 p) (R f 0 p) (R f 1 p) +
      (diff 1 (primitive X (R f 2)) p-diff 2 (primitive X (R f 1)) p) +
      (diff 2 (primitive Y (R f 0)) p-diff 0 (primitive Y (R f 2)) p) := by
  simp only [product_log,tr3_conjugate,u,v,s,zero_add,primitive_diff (smooth_R f _)]
  rw [mixed_trace _ _ _ _ _ xy]
  simp only [tr3,←maurer_cartan,mul_sub,trace_sub]

end OM5.BundleFrame
