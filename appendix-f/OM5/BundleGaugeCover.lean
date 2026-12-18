module
public import OM5.BundleGaugeChange
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.Periodic

/-! Pulling an actual matrix transport back along an integral cover of
the sigma circle multiplies the integrated cubic form by its signed degree. -/
@[expose] public noncomputable section
namespace OM5.BundleGaugeChange
open BundleFrame BundleGaugeCS Matrix MeasureTheory
open BundleProjector (Cube e)
set_option backward.isDefEq.respectTransparency false
variable {N : Type*} [Fintype N] [DecidableEq N]

def factor (t : ℝ) (i : Fin 3) : ℝ := if i=2 then t else 1

def scale (t : ℝ) : Cube →L[ℝ] Cube := ContinuousLinearMap.pi fun i=>
  factor t i • ContinuousLinearMap.proj (R:=ℝ) (φ:=fun _:Fin 3=>ℝ) i

theorem scale_apply (t : ℝ) (p : Cube) (i : Fin 3) : scale t p i=factor t i*p i := rfl

theorem scale_basis (t : ℝ) (i : Fin 3) : scale t (e i)=factor t i • e i := by
  funext j; rw [scale_apply]
  by_cases eq : j=i
  · subst j;rfl
  · simp [e,Pi.single_eq_of_ne eq]

def cover (t : ℝ) (f : Transport N) : Transport N where
  val p := f.val (scale t p)
  inv p := f.inv (scale t p)
  smooth a b := (f.smooth a b).comp (scale t).contDiff
  smoothInv a b := (f.smoothInv a b).comp (scale t).contDiff
  mulInv p := f.mulInv _
  invMul p := f.invMul _

theorem covered_log (t : ℝ) (f : Transport N) (i : Fin 3) (p : Cube) :
    R (cover t f) i p=(factor t i : ℂ) • R f i (scale t p) := by
  have d : D i (cover t f).val p=(factor t i:ℂ) • D i f.val (scale t p) := by
    ext a b
    have h := (((f.C1 a b).differentiable (by norm_num) (scale t p)).hasFDerivAt.comp p (scale t).hasFDerivAt).fderiv
    have eq := congrArg (fun m : Cube →L[ℝ] ℂ=>m (e i)) h
    simpa only [D,diff,cover,Function.comp_def,ContinuousLinearMap.comp_apply,scale_basis,
      map_smul,Complex.real_smul,Matrix.smul_apply,smul_eq_mul] using! eq
  change D i (cover t f).val p*f.inv _=_
  rw [d,Matrix.smul_mul];rfl

theorem covered_cubic (t : ℝ) (f : Transport N) (p : Cube) :
    cubic (cover t f) p=(t:ℂ)*cubic f (scale t p) := by
  simp [cubic,covered_log,factor,tr3,Matrix.smul_mul,Matrix.trace_smul]

theorem cover_integral (k : ℤ) (f : Transport N)
    (h : ∀u v,Function.Periodic (fun s=>cubic f ![u,v,s]) 1) :
    cs (cover k f)=(k:ℂ)*cs f := by
  have sv (t u v s : ℝ) : scale t ![u,v,s]=![u,v,t*s] := by
    funext i;fin_cases i <;> simp [scale_apply,factor]
  have sigma (u v : ℝ) :
      (∫s in (0:ℝ)..1, (k:ℂ)*cubic f ![u,v,(k:ℝ)*s])=(k:ℂ)*(∫s in (0:ℝ)..1,cubic f ![u,v,s]) := by
    let F := fun s:ℝ=>cubic f ![u,v,s]
    have c : Continuous F := (cubic_continuous f).comp
      (continuous_const.matrixVecCons (continuous_const.matrixVecCons (continuous_id.matrixVecCons continuous_const)))
    have p := (h u v).intervalIntegral_add_zsmul_eq k 0 (fun _ _=>c.intervalIntegrable ..)
    have d := intervalIntegral.smul_integral_comp_mul_left (a:=0) (b:=1) F (k:ℝ)
    rw [intervalIntegral.integral_const_mul]
    calc _=(∫s in (0:ℝ)..(k:ℝ),F s) := by simpa [F,Complex.real_smul] using d
         _=_ := by simpa [F,zsmul_eq_mul] using p
  unfold cs BundleFrame.integral
  simp_rw [covered_cubic,sv,Complex.ofReal_intCast,sigma,intervalIntegral.integral_const_mul]
  ring

/-- A gauge can be specified on a cut cube. Agreement on open collars
ensures all logarithmic derivatives descend to the glued torus. -/
def TorusGauge (g : Transport N) := ∀i (p : Cube), p i=0 →
  ∀ᶠ x in nhds p, g.val (x+e i)=g.val x

private theorem shift_deriv (A : Cube→Mat N) (i : Fin 3) (w p : Cube) :
    D i (fun x=>A (x+w)) p=D i A (p+w) := by
  ext a b
  exact congrArg (fun d : Cube →L[ℝ] ℂ=>d (e i)) (fderiv_comp_add_right (f:=fun x=>A x a b) w)

theorem collar_matching {g : Transport N} (h : TorusGauge g) : Matching (L g) := by
  intro i j p
  let q := Function.update p i 0
  have near := h i q (Function.update_self ..)
  have shift : Function.update p i 1=q+e i := by
    funext k;by_cases eq : k=i
    · subst k;simp [q,e]
    · simp [q,e,Function.update_of_ne eq,Pi.single_eq_of_ne eq]
  have inv : g.inv (q+e i)=g.inv q := by
    calc _=g.inv (q+e i)*(g.val q*g.inv q) := by rw [g.mulInv,mul_one]
         _=g.inv q := by rw [←mul_assoc,←near.self_of_nhds,g.invMul,one_mul]
  have d : D j g.val (q+e i)=D j g.val q := by
    rw [←shift_deriv]
    ext a b
    have eq : (fun x=>g.val (x+e i) a b) =ᶠ[nhds q] (fun x=>g.val x a b) :=
      near.mono (fun x eq=>congrArg (fun m:Mat N=>m a b) eq)
    exact congrArg (fun m : Cube →L[ℝ] ℂ=>m (e j)) eq.fderiv_eq
  rw [shift,L,L,inv,d]

end OM5.BundleGaugeChange
