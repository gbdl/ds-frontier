module
public import OM5.BundleCurvature

/-! A real primitive for the computed four-form on arbitrary oriented
polar-coordinate boxes. Reduction modulo ℤ gives its cubical boundary
law. All three tangential directions and all radial intervals can be
subdivided. -/
@[expose] public noncomputable section
namespace OM5.BundleFilling
open BundleProjector MeasureTheory

def primitive (x : ℝ) := 3*x^2-2*x^3
def vPrimitive (v : ℝ) := Real.sin (turn v)^2
def sigmaPrimitive (s : ℝ) := s/2-Real.sin (2*Real.pi*s)/(4*Real.pi)

theorem vDerivative (v : ℝ) : HasDerivAt vPrimitive
    (2*Real.sin (turn v)*Real.cos (turn v)*deriv turn v) v := by
  have d := (((turn_smooth 1).differentiable (by norm_num) v).hasDerivAt.sin).pow 2
  convert d using 1
  · rfl
  · ring

theorem sigmaDerivative (s : ℝ) : HasDerivAt sigmaPrimitive (Real.sin (Real.pi*s)^2) s := by
  have d := ((hasDerivAt_id s).div_const 2).sub ((((hasDerivAt_id s).const_mul (2*Real.pi)).sin).div_const (4*Real.pi))
  convert d using 1
  · rfl
  · rw [show 2*Real.pi*id s=2*(Real.pi*s) by dsimp;ring,Real.cos_two_mul]
    have h := Real.sin_sq_add_cos_sq (Real.pi*s)
    field_simp [Real.pi_ne_zero]
    nlinarith only [h]

def angularBox (a b : Cube) : ℝ := -(2/3)*(b 0-a 0)*(vPrimitive (b 1)-vPrimitive (a 1))*
  (sigmaPrimitive (b 2)-sigmaPrimitive (a 2))

theorem angular_integral (a b : Cube) :
    (∫u in a 0..b 0, ∫v in a 1..b 1, ∫s in a 2..b 2,density u v s)=angularBox a b := by
  have s := intervalIntegral.integral_eq_sub_of_hasDerivAt (a:=a 2) (b:=b 2)
    (fun x _=>sigmaDerivative x) ((Real.continuous_sin.comp (continuous_const.mul continuous_id)).pow 2 |>.intervalIntegrable ..)
  have c : Continuous (fun v=>2*Real.sin (turn v)*Real.cos (turn v)*deriv turn v) :=
    (((continuous_const.mul (Real.continuous_sin.comp (turn_smooth 1).continuous)).mul
      (Real.continuous_cos.comp (turn_smooth 1).continuous)).mul ((turn_smooth 1).continuous_deriv (by norm_num)))
  have v := intervalIntegral.integral_eq_sub_of_hasDerivAt (a:=a 1) (b:=b 1) (fun x _=>vDerivative x) (c.intervalIntegrable ..)
  have inside (u v' : ℝ) : (∫s' in a 2..b 2,density u v' s')=
      (-(2/3)*(2*Real.sin (turn v')*Real.cos (turn v')*deriv turn v'))*(sigmaPrimitive (b 2)-sigmaPrimitive (a 2)) := by
    simp_rw [density_computed,intervalIntegral.integral_const_mul,s]
  have middle (u : ℝ) : (∫v' in a 1..b 1,∫s' in a 2..b 2,density u v' s')=
      (-(2/3)*(vPrimitive (b 1)-vPrimitive (a 1)))*(sigmaPrimitive (b 2)-sigmaPrimitive (a 2)) := by
    simp_rw [inside]
    rw [intervalIntegral.integral_mul_const,intervalIntegral.integral_const_mul,v]
  simp_rw [middle]
  rw [intervalIntegral.integral_const]
  simp only [angularBox,smul_eq_mul];ring

def boundaryPotential (f : ℝ→ℝ) (r : ℝ) (a b : Cube) : ℝ := primitive (f r)*angularBox a b

theorem box_stokes (f : ℝ→ℝ) (c : ContDiff ℝ 1 f) (a b : Cube) (l h : ℝ) :
    (∫u in a 0..b 0, ∫v in a 1..b 1, ∫s in a 2..b 2, ∫r in l..h,
      characteristic f ![u,v,s] r)=boundaryPotential f h a b-boundaryPotential f l a b := by
  have pt (u v s r : ℝ) : characteristic f ![u,v,s] r =
      (deriv f r*(6*(f r-(f r)^2)))*density u v s := by
    rw [from_derivatives f c,pontryagin]
    unfold right
    rw [BundleCollar.factor _ _ (show (wallU u v s)⁻¹*wallU u v s=1 by rw [wallU_inverse];exact (transport_inverse ..).1)]
    change _ = _*BundleCollar.surfaceDensity _ _ _
    ring
  have d (r : ℝ) : HasDerivAt (fun x=>primitive (f x)) (deriv f r*(6*(f r-(f r)^2))) r := by
    have dx := (c.differentiable (by norm_num) r).hasDerivAt
    convert ((dx.pow 2).const_mul 3).sub ((dx.pow 3).const_mul 2) using 1
    · funext y;simp [primitive]
    · ring
  have dc : Continuous (fun r=>deriv f r*(6*(f r-(f r)^2))) :=
    (c.continuous_deriv (by norm_num)).mul (continuous_const.mul (c.continuous.sub (c.continuous.pow 2)))
  have ft := intervalIntegral.integral_eq_sub_of_hasDerivAt (a:=l) (b:=h) (fun x _=>d x) (dc.intervalIntegrable ..)
  simp_rw [pt,intervalIntegral.integral_mul_const,ft,intervalIntegral.integral_const_mul]
  rw [angular_integral]
  simp [boundaryPotential];ring

theorem split_face (f : ℝ→ℝ) (r : ℝ) (a b : Cube) (i : Fin 3) (m : ℝ) :
    boundaryPotential f r a (Function.update b i m)+boundaryPotential f r (Function.update a i m) b=
      boundaryPotential f r a b := by
  fin_cases i <;> simp [boundaryPotential,angularBox,Function.update] <;> ring

theorem cap_value : boundaryPotential taper 1 (fun _=>0) (fun _=>1)= -1/3 ∧
    boundaryPotential taper 0 (fun _=>0) (fun _=>1)=0 := by
  simp [boundaryPotential,angularBox,vPrimitive,sigmaPrimitive,primitive,turn_low 0 (by norm_num),
    turn_high 1 (by norm_num),inside 0 (by norm_num),outside 1 (by norm_num)]
  norm_num

end OM5.BundleFilling
