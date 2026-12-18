module
public import OM5.BundleFrameMatrix
public import Mathlib.MeasureTheory.Integral.Prod

/-! Integration of coordinate derivatives with matching opposite faces.
The cube integral has the fixed order u,v,σ used in the manuscript. -/
@[expose] public noncomputable section
namespace OM5.BundleFrame
open Matrix MeasureTheory Set
open BundleProjector (Cube e)
set_option backward.isDefEq.respectTransparency false

def integral (f : Cube→ℂ) := ∫u in (0:ℝ)..1,∫v in (0:ℝ)..1,∫s in (0:ℝ)..1,f ![u,v,s]

private theorem vec_cont {X : Type*} [TopologicalSpace X] {u v s : X→ℝ}
    (a : Continuous u) (b : Continuous v) (c : Continuous s) :
    Continuous (fun x=>![u x,v x,s x]) :=
  a.matrixVecCons (b.matrixVecCons (c.matrixVecCons continuous_const))

private theorem int_cont {X : Type*} [TopologicalSpace X] {f : X→ℝ→ℂ}
    (h : Continuous (Function.uncurry f)) : Continuous (fun x=>∫s in (0:ℝ)..1,f x s) :=
  intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' h 0 1

private theorem swap {f : ℝ→ℝ→ℂ} (h : Continuous (Function.uncurry f)) :
    (∫x in (0:ℝ)..1,∫y in (0:ℝ)..1,f x y)=(∫y in (0:ℝ)..1,∫x in (0:ℝ)..1,f x y) := by
  simp_rw [intervalIntegral.integral_of_le (by norm_num : (0:ℝ)≤1),←integral_Icc_eq_integral_Ioc]
  apply integral_integral_swap
  rw [Measure.prod_restrict]
  exact h.continuousOn.integrableOn_compact (isCompact_Icc.prod isCompact_Icc)

private theorem pair_cont {X : Type*} [TopologicalSpace X] {f : Cube→ℂ} (h : Continuous f)
    {u v s : X×ℝ→ℝ} (a : Continuous u) (b : Continuous v) (c : Continuous s) :
    Continuous (fun x : X=>∫t in (0:ℝ)..1,f ![u (x,t),v (x,t),s (x,t)]) :=
  int_cont (h.comp (vec_cont a b c))

private theorem both_cont {f : Cube→ℂ} (h : Continuous f) :
    Continuous (fun u : ℝ=>∫v in (0:ℝ)..1,∫s in (0:ℝ)..1,f ![u,v,s]) :=
  int_cont (pair_cont h (by fun_prop : Continuous (fun p : (ℝ×ℝ)×ℝ=>p.1.1))
    (by fun_prop : Continuous (fun p : (ℝ×ℝ)×ℝ=>p.1.2)) continuous_snd)

theorem integral_add {f g : Cube→ℂ} (hf : Continuous f) (hg : Continuous g) :
    integral (fun p=>f p+g p)=integral f+integral g := by
  have cin (h : Cube→ℂ) (c : Continuous h) (u v : ℝ) :
      Continuous (fun s=>h ![u,v,s]) := c.comp (vec_cont continuous_const continuous_const continuous_id)
  have cmid (h : Cube→ℂ) (c : Continuous h) (u : ℝ) :
      Continuous (fun v : ℝ=>∫s in (0:ℝ)..1,h ![u,v,s]) :=
    pair_cont c continuous_const continuous_fst continuous_snd
  unfold integral
  simp_rw [intervalIntegral.integral_add ((cin f hf _ _).intervalIntegrable ..) ((cin g hg _ _).intervalIntegrable ..),
    intervalIntegral.integral_add ((cmid f hf _).intervalIntegrable ..) ((cmid g hg _).intervalIntegrable ..)]
  exact intervalIntegral.integral_add ((both_cont hf).intervalIntegrable ..) ((both_cont hg).intervalIntegrable ..)

theorem integral_neg (f : Cube→ℂ) : integral (fun p=> -f p)= -integral f := by
  simp only [integral,intervalIntegral.integral_neg]

theorem diff_cont {f : Cube→ℂ} (h : ContDiff ℝ 1 f) (i : Fin 3) : Continuous (diff i f) := by
  exact (h.continuous_fderiv (by norm_num)).clm_apply continuous_const

/-- Equality of just the two opposite faces perpendicular to the specified direction. -/
def Faces (i : Fin 3) (f : Cube→ℂ) := ∀p : Cube,f (Function.update p i 1)=f (Function.update p i 0)

private theorem slot {f : Cube→ℂ} (h : ContDiff ℝ 1 f) (i : Fin 3) (p : Cube) :
    HasDerivAt (fun t=>f (Function.update p i t)) (diff i f p) (p i) := by
  have a : HasFDerivAt f (fderiv ℝ f p) (Function.update p i (p i)) := by
    simpa only [Function.update_eq_self] using (h.differentiable (by norm_num) p).hasFDerivAt
  exact a.comp_hasDerivAt _ (hasDerivAt_update p i (p i))

theorem derivative_integral {f : Cube→ℂ} (h : ContDiff ℝ 1 f) (i : Fin 3) (faces : Faces i f) :
    integral (diff i f)=0 := by
  have c := diff_cont h i
  have direct (p : Cube) :
      (∫t in (0:ℝ)..1,diff i f (Function.update p i t))=0 := by
    have d (t : ℝ) : HasDerivAt (fun s=>f (Function.update p i s)) (diff i f (Function.update p i t)) t := by
      simpa only [Function.update_self,Function.update_idem] using slot h i (Function.update p i t)
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t _=>d t)
      ((c.comp ((continuous_update i).comp (continuous_const.prodMk continuous_id))).intervalIntegrable ..),faces,sub_self]
  unfold integral
  fin_cases i
  · change (∫u in (0:ℝ)..1,∫v in (0:ℝ)..1,∫s in (0:ℝ)..1,diff 0 f ![u,v,s])=0
    have first (v s : ℝ) : (∫u in (0:ℝ)..1,diff 0 f ![u,v,s])=0 := by
      convert direct ![0,v,s] using 2
      funext t; congr 1; funext k;fin_cases k <;> simp [Function.update]
    rw [swap (f:=fun u v=>∫s in (0:ℝ)..1,diff 0 f ![u,v,s]) (pair_cont c (by fun_prop : Continuous (fun p : (ℝ×ℝ)×ℝ=>p.1.1))
      (by fun_prop : Continuous (fun p : (ℝ×ℝ)×ℝ=>p.1.2)) continuous_snd)]
    have inner (v : ℝ) :
        (∫u in (0:ℝ)..1,∫s in (0:ℝ)..1,diff 0 f ![u,v,s])=0 := by
      rw [swap (f:=fun u s=>diff 0 f ![u,v,s]) (c.comp (vec_cont continuous_fst continuous_const continuous_snd))]
      simp_rw [first];simp
    simp_rw [inner];simp
  · change (∫u in (0:ℝ)..1,∫v in (0:ℝ)..1,∫s in (0:ℝ)..1,diff 1 f ![u,v,s])=0
    have second (u s : ℝ) : (∫v in (0:ℝ)..1,diff 1 f ![u,v,s])=0 := by
      convert direct ![u,0,s] using 2
      funext t;congr 1;funext k;fin_cases k <;> simp [Function.update]
    have inner (u : ℝ) :
        (∫v in (0:ℝ)..1,∫s in (0:ℝ)..1,diff 1 f ![u,v,s])=0 := by
      rw [swap (f:=fun v s=>diff 1 f ![u,v,s]) (c.comp (vec_cont continuous_const continuous_fst continuous_snd))]
      simp_rw [second];simp
    simp_rw [inner];simp
  · change (∫u in (0:ℝ)..1,∫v in (0:ℝ)..1,∫s in (0:ℝ)..1,diff 2 f ![u,v,s])=0
    have last (u v : ℝ) : (∫s in (0:ℝ)..1,diff 2 f ![u,v,s])=0 := by
      convert direct ![u,v,0] using 2
      funext t;congr 1;funext k;fin_cases k <;> simp [Function.update]
    simp_rw [last];simp

end OM5.BundleFrame
