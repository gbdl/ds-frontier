module
public import OM5.BundleGaugeWinding
public import Mathlib.Analysis.Calculus.Deriv.Prod

/-! A difference formula for the integrals along a family of torus gauges.
The logarithms enter cubically in their difference. -/
@[expose] public noncomputable section
namespace OM5.BundleGaugeChange
open Matrix BundleFrame BundleGaugeCS
open BundleProjector (Cube e)
set_option backward.isDefEq.respectTransparency false
variable {N : Type*} [Fintype N] [DecidableEq N]

def reverse (g : Transport N) (h : Reg 2 g.inv) : Transport N :=
  ⟨g.inv, g.val, h, g.C1, g.invMul, g.mulInv⟩

private theorem reverse_log (g : Transport N) (h : Reg 2 g.inv) (i : Fin 3) (p : Cube) :
    R (reverse g h) i p= -L g i p := by
  have d := product g.smoothInv g.C1 i p
  simp_rw [g.invMul] at d
  have z : D i (fun _:Cube=>(1:Mat N)) p=0 := by ext; simp [D,diff]
  rw [z] at d
  exact eq_neg_of_add_eq_zero_left d.symm

theorem collar_values {g : Transport N} (hg : TorusGauge g) (i : Fin 3) (p : Cube) :
    g.val (Function.update p i 1)=g.val (Function.update p i 0) := by
  have shift : Function.update p i 1=Function.update p i 0+e i := by
    funext k;by_cases eq : k=i
    · subst k;simp [e]
    · simp [e,Function.update_of_ne eq,Pi.single_eq_of_ne eq]
  rw [shift];exact (hg i _ (Function.update_self ..)).self_of_nhds

theorem collar_right {g : Transport N} (hg : TorusGauge g) : Matching (R g) := by
  have c (p : Cube) (i : Fin 3) : R g i p=g.val p*L g i p*g.inv p := by
    simp only [R,L,←mul_assoc,g.mulInv,one_mul]
  intro i j p
  have eq := collar_values hg i p
  have inv : g.inv (Function.update p i 1)=g.inv (Function.update p i 0) := by
    have h : g.inv (Function.update p i 1)*g.val (Function.update p i 0)=1 := by rw [←eq,g.invMul]
    calc _=g.inv (Function.update p i 1)*(g.val (Function.update p i 0)*g.inv (Function.update p i 0)) := by rw [g.mulInv,mul_one]
         _=_ := by rw [←mul_assoc,h,one_mul]
  rw [c,c,eq,inv,collar_matching hg]

def difference (f g : Transport N) (i : Fin 3) (p : Cube) := L f i p-L g i p

theorem difference_formula (f g : Transport N) (hf : TorusGauge f) (hg : TorusGauge g) (reg : Reg 2 g.inv) :
    cs f-cs g= (-1/(48*(Real.pi:ℂ)^2))*integral
      (fun p=>tr3 (difference f g 2 p) (difference f g 0 p) (difference f g 1 p)) := by
  let b := reverse g reg
  have rb (i : Fin 3) (p : Cube) : R b i p= -L g i p := reverse_log g reg i p
  have matchB : Matching (R b) := by intro i j p;rw [rb,rb,collar_matching hg]
  have neg (p : Cube) : cubic b p= -cubic g p := by
    have pure (i : Fin 3) : R g i p=g.val p*L g i p*g.inv p := by simp only [R,L,←mul_assoc,g.mulInv,one_mul]
    unfold cubic
    rw [pure 2,pure 0,pure 1,tr3_conjugate,rb,rb,rb]
    simp only [tr3,BundleFrame.comm,neg_mul,mul_neg,neg_neg,trace_neg]
  have diffEq (p : Cube) : cubic (compose f b) p=tr3 (difference f g 2 p) (difference f g 0 p) (difference f g 1 p) := by
    change changed f b p=_
    simp only [changed,product_log,tr3_conjugate,rb,difference,sub_eq_add_neg]
  rw [←funext diffEq,integrated (collar_matching hf) matchB,funext neg,integral_neg,cs,cs]
  ring

def parameterD (F : ℝ×Cube→ℂ) (q : ℝ×Cube) := fderiv ℝ F q ((1:ℝ),(0:Cube))

def divided (F : ℝ×Cube→ℂ) (a : ℝ) (q : ℝ×Cube) :=
  ∫r in (0:ℝ)..1, parameterD F (a+r*(q.1-a),q.2)

theorem divided_cont {F : ℝ×Cube→ℂ} (h : ContDiff ℝ 1 F) (a : ℝ) : Continuous (divided F a) := by
  have c : Continuous (parameterD F) := (h.continuous_fderiv (by norm_num)).clm_apply continuous_const
  apply intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' (a₀:=0) (b₀:=1)
  exact c.comp (by fun_prop)

theorem divided_eq {F : ℝ×Cube→ℂ} (h : ContDiff ℝ 1 F) (a t : ℝ) (x : Cube) :
    ((t-a:ℝ):ℂ)*divided F a (t,x)=F (t,x)-F (a,x) := by
  let f := fun r:ℝ=>(a+r*(t-a),x)
  have jet (r : ℝ) : HasDerivAt f ((t-a),(0:Cube)) r := by
    apply HasDerivAt.prodMk
    · simpa using (((hasDerivAt_id r).mul_const (t-a)).const_add a)
    · exact hasDerivAt_const _ _
  have df (r : ℝ) : HasDerivAt (fun z=>F (f z)) (((t-a:ℝ):ℂ)*parameterD F (f r)) r := by
    have m := ((h.differentiable (by norm_num) (f r)).hasFDerivAt.comp_hasDerivAt r (jet r))
    have e : ((t-a),(0:Cube))=(t-a) • ((1:ℝ),(0:Cube)) := by simp
    simpa only [e,map_smul,Complex.real_smul,parameterD,Function.comp_def] using m
  have c : Continuous (parameterD F) := (h.continuous_fderiv (by norm_num)).clm_apply continuous_const
  have cf : Continuous f := by dsimp [f];fun_prop
  have v := intervalIntegral.integral_eq_sub_of_hasDerivAt (a:=0) (b:=1) (fun r _=>df r)
    ((continuous_const.mul (c.comp cf)).intervalIntegrable ..)
  simpa [divided,f,intervalIntegral.integral_const_mul] using v

end OM5.BundleGaugeChange
