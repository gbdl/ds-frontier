module
public import OM5.BundleGaugeVariation

/-! Smooth homotopies of torus gauges preserve the integrated Maurer--Cartan
three-form. The proof uses the cubically vanishing difference of two
nearby gauges. It applies in every finite complex matrix representation. -/
@[expose] public noncomputable section
namespace OM5.BundleGaugeChange
open Matrix BundleFrame BundleGaugeCS Filter
open BundleProjector (Cube e)
open scoped Topology
set_option backward.isDefEq.respectTransparency false
variable {N : Type*} [Fintype N] [DecidableEq N]

private theorem param_integral {X : Type*} [TopologicalSpace X] {F : X→ℝ→ℂ}
    (c : Continuous (Function.uncurry F)) : Continuous (fun x=>∫r in (0:ℝ)..1, F x r) :=
  intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' c 0 1

theorem cube_param {F : ℝ×Cube→ℂ} (h : Continuous F) :
    Continuous (fun t=>integral (fun p=>F (t,p))) := by
  let cp : (((ℝ×ℝ)×ℝ)×ℝ)→ℝ×Cube := fun z=>(z.1.1.1,![z.1.1.2,z.1.2,z.2])
  have c : Continuous cp := continuous_fst.fst.fst.prodMk
    (continuous_fst.fst.snd.matrixVecCons (continuous_fst.snd.matrixVecCons (continuous_snd.matrixVecCons continuous_const)))
  exact param_integral (param_integral (param_integral (h.comp c)))

/-- Regularity of a path of gauges, expressed on their matrix entries.
The spatial logarithms of a jointly C² family are jointly C¹. -/
structure GaugePath (N : Type*) [Fintype N] [DecidableEq N] where
  frame : ℝ→Transport N
  glued : ∀t,TorusGauge (frame t)
  inverseRegular : ∀t,Reg 2 (frame t).inv
  logs : ∀i a b,ContDiff ℝ 1 (fun q:ℝ×Cube=>L (frame q.1) i q.2 a b)

def slopeMatrix (H : GaugePath N) (a : ℝ) (i : Fin 3) (q : ℝ×Cube) : Mat N :=
  fun b c=>divided (fun z=>L (H.frame z.1) i z.2 b c) a q

theorem difference_slope (H : GaugePath N) (a t : ℝ) (i : Fin 3) (p : Cube) :
    difference (H.frame t) (H.frame a) i p=((t-a:ℝ):ℂ) • slopeMatrix H a i (t,p) := by
  ext b c
  exact (divided_eq (H.logs i b c) a t p).symm

private theorem cubic_scale (w : ℂ) (A B C : Mat N) :
    tr3 (w • A) (w • B) (w • C)=w^3*tr3 A B C := by
  simp only [tr3,BundleFrame.comm,Matrix.smul_mul,Matrix.mul_smul,smul_smul,←smul_sub,Matrix.trace_smul,smul_eq_mul]
  ring

def remainder (H : GaugePath N) (a t : ℝ) :=
  (-1/(48*(Real.pi:ℂ)^2))*integral (fun p=>
    tr3 (slopeMatrix H a 2 (t,p)) (slopeMatrix H a 0 (t,p)) (slopeMatrix H a 1 (t,p)))

theorem remainder_cont (H : GaugePath N) (a : ℝ) : Continuous (remainder H a) := by
  let m := slopeMatrix H a
  have c (i j k) : Continuous (fun q=>m i q j k) := divided_cont (H.logs i j k) a
  have prod {A B : ℝ×Cube→Mat N} (x : ∀j k,Continuous (fun q=>A q j k))
      (y : ∀j k,Continuous (fun q=>B q j k)) (j k : N) : Continuous (fun q=>(A q*B q) j k) :=
    continuous_finset_sum _ (fun l _=>(x j l).mul (y l k))
  have comm (j k : N) : Continuous (fun q=>BundleFrame.comm (m 0 q) (m 1 q) j k) :=
    (prod (c 0) (c 1) j k).sub (prod (c 1) (c 0) j k)
  exact continuous_const.mul (cube_param (F:=fun q=>tr3 (m 2 q) (m 0 q) (m 1 q))
    (continuous_finset_sum _ (fun j _=>prod (c 2) comm j j)))

theorem cubic_variation (H : GaugePath N) (a t : ℝ) :
    cs (H.frame t)-cs (H.frame a)=((t-a:ℝ):ℂ)^3*remainder H a t := by
  rw [difference_formula _ _ (H.glued _) (H.glued _) (H.inverseRegular a)]
  unfold remainder integral
  simp_rw [difference_slope,cubic_scale,intervalIntegral.integral_const_mul]
  ring

theorem path_derivative (H : GaugePath N) (a : ℝ) : HasDerivAt (fun t=>cs (H.frame t)) 0 a := by
  rw [hasDerivAt_iff_tendsto_slope_zero]
  have c : Continuous (fun t:ℝ=>(t:ℂ)^2*remainder H a (a+t)) :=
    (Complex.continuous_ofReal.pow 2).mul ((remainder_cont H a).comp (continuous_const.add continuous_id))
  have lim := (c.continuousAt (x:=0)).tendsto.mono_left (nhdsWithin_le_nhds : 𝓝[≠] (0:ℝ)≤𝓝 0)
  apply (show Tendsto (fun t:ℝ=>(t:ℂ)^2*remainder H a (a+t)) (𝓝[≠] 0) (𝓝 0) by simpa using lim).congr'
  filter_upwards [self_mem_nhdsWithin] with t ht
  have h : (t:ℂ)≠0 := by exact_mod_cast (show t≠0 from ht)
  rw [cubic_variation,add_sub_cancel_left,Complex.real_smul,Complex.ofReal_inv]
  field_simp

/-- Every smooth gauge in the same component as a given explicit winding
has the same normalized shift, without a winding or integrality hypothesis. -/
theorem homotopy_invariance (H : GaugePath N) (a b : ℝ) : cs (H.frame a)=cs (H.frame b) :=
  is_const_of_deriv_eq_zero (fun t=>(path_derivative H t).differentiableAt)
    (fun t=>(path_derivative H t).deriv) a b

theorem entire_component (H : GaugePath BundleFrame.Cubic.Index) (n : ℤ) (h : H.frame 0=large n) :
    cs (H.frame 1)= -(n:ℂ) ∧ cs (compose (H.frame 1) V)= -(1/3:ℂ)-n := by
  have base := (homotopy_invariance H 1 0).trans (congrArg cs h)
  have wind := base.trans (all_windings n).2.1
  have v := winding_cover 1
  have original : cs V= -(1/3:ℂ) := by
    change (-1/(48*(Real.pi:ℂ)^2))*integral
      (changed (torusPath BundleFrame.Exceptional.genX BundleFrame.Exceptional.genY) BundleFrame.Exceptional.fullTransport)=_
    simpa only [neg_div] using BundleFrame.Exceptional.normalized_periodic27
  have add : cs (compose (H.frame 1) V)=cs (H.frame 1)+cs V := by
    unfold cs
    rw [integrated (collar_matching (H.glued 1)) (show Matching (R V) from BundleFrame.Exceptional.periodic27),mul_add]
  exact ⟨wind,by rw [add,wind,original];ring⟩

end OM5.BundleGaugeChange
