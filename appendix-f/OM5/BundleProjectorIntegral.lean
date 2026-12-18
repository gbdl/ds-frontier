module
public import OM5.BundleProjectorTransport
public import Mathlib.Analysis.Calculus.ContDiff.Deriv

/-! The normalized cubic trace of the three actual derivatives of the
smooth transport on the oriented cut cube. -/
@[expose] public noncomputable section
namespace OM5.BundleProjector
open Matrix PhysicalWall
open scoped Matrix
set_option backward.isDefEq.respectTransparency false

/-- The interpolation is constant in collars of both v faces. -/
def turn (v : ℝ) := (Real.pi/2)*Real.smoothTransition (2*v-1/2)

theorem turn_low (v : ℝ) (h : v≤1/4) : turn v=0 := by
  rw [turn,Real.smoothTransition.zero_of_nonpos (by linarith : 2*v-1/2≤0),mul_zero]
theorem turn_high (v : ℝ) (h : 3/4≤v) : turn v=Real.pi/2 := by
  rw [turn,Real.smoothTransition.one_of_one_le (by linarith : 1≤2*v-1/2),mul_one]

theorem turn_smooth (n : ℕ) : ContDiff ℝ n turn :=
  contDiff_const.mul (Real.smoothTransition.contDiff.comp (by fun_prop))

def wallU (u v σ : ℝ) := U u (turn v) σ

theorem wallU_inverse (u v σ : ℝ) : (wallU u v σ)⁻¹ = Ui u (turn v) σ :=
  Matrix.inv_eq_left_inv (transport_inverse u (turn v) σ).1

def logsU (u v σ : ℝ) := (wallU u v σ)⁻¹*dm (fun t=>wallU t v σ) u
def logsV (u v σ : ℝ) := (wallU u v σ)⁻¹*dm (fun t=>wallU u t σ) v
def logsSigma (u v σ : ℝ) := (wallU u v σ)⁻¹*dm (wallU u v) σ

def normalizedTrace (u v σ : ℝ) : ℂ :=
  (-1/(8*(Real.pi:ℂ)^2))*(logsSigma u v σ*(logsU u v σ*logsV u v σ-logsV u v σ*logsU u v σ)).trace

def density (u v σ : ℝ) := (normalizedTrace u v σ).re

theorem profile_dm (u v σ : ℝ) : dm (fun t=>wallU u t σ) v =
    ((deriv turn v:ℝ):ℂ) • dm (fun t=>U u t σ) (turn v) := by
  have df := ((turn_smooth 1).differentiable (by norm_num) v).hasDerivAt
  have j := jet_Uv u (turn v) σ
  ext i l
  have h := (j i l).scomp v df
  simpa only [wallU,dm,Matrix.smul_apply,smul_eq_mul,j.value,Complex.real_smul] using! h.deriv

theorem trace_computed (u v σ : ℝ) :
    normalizedTrace u v σ = -(2/3:ℂ)*
      ((2*Real.sin (turn v)*Real.cos (turn v)*deriv turn v:ℝ):ℂ)*((Real.sin (Real.pi*σ):ℝ):ℂ)^2 := by
  let F := frame u (turn v)
  let G := inverseFrame u (turn v)
  let X := Lu σ (turn v)
  let Y := Lv σ
  let h : ℂ := (deriv turn v:ℝ)
  have inv : G*F=1 := (frame_inverse ..).2
  obtain ⟨du,dv,ds⟩ := logarithms u (turn v) σ
  have lx : logsU u v σ=conjBy F G X := by rw [logsU,wallU_inverse];exact du
  have ly : logsV u v σ=conjBy F G (h • Y) := by
    rw [logsV,wallU_inverse,profile_dm,Matrix.mul_smul,dv]
    simp only [h,Y,F,G,conjBy,Matrix.mul_smul,Matrix.smul_mul]
  have lz : logsSigma u v σ=conjBy F G Tσ := by rw [logsSigma,wallU_inverse];exact ds
  rw [normalizedTrace,lx,ly,lz,conjBy_mul inv,conjBy_mul inv,conjBy_sub,conjBy_mul inv,conjBy_trace inv]
  have scaled : h • Y=projectorOffDiagonal (((rotor σ-1)/rotor σ)*h) ((rotor σ-1)*h) := by
    ext i j;fin_cases i <;> fin_cases j <;> simp [Y,Lv,projectorOffDiagonal,mul_comm]
  have ts : Tσ=(2*(Real.pi:ℂ)*Complex.I) • Matrix.diagonal ![-2/3,1/3,1/3] := by
    ext i j;fin_cases i <;> fin_cases j <;> simp [Tσ,iu,κ,Matrix.diagonal_apply] <;> ring
  rw [scaled,ts]
  dsimp only [X,Lu,iu,κ,h]
  convert flat_trace σ (turn v) (deriv turn v) using 1 <;> push_cast <;> ring

theorem density_computed (u v σ : ℝ) : density u v σ =
    (-(2/3:ℝ)*(2*Real.sin (turn v)*Real.cos (turn v)*deriv turn v))*(Real.sin (Real.pi*σ))^2 := by
  have e : normalizedTrace u v σ=((( -(2/3:ℝ)*(2*Real.sin (turn v)*Real.cos (turn v)*deriv turn v))*(Real.sin (Real.pi*σ))^2:ℝ):ℂ) := by
    rw [trace_computed];push_cast;ring
  rw [density,e,Complex.ofReal_re]

/-- No supplied interpolating map, derivative, logarithm, or integrand.
The orientation is du ∧ dv ∧ dσ. -/
theorem generic_cube :
    (∫ u in (0:ℝ)..1, ∫ v in (0:ℝ)..1, ∫ σ in (0:ℝ)..1, density u v σ) = -1/3 := by
  let g := fun v=>2*Real.sin (turn v)*Real.cos (turn v)*deriv turn v
  have dg (v : ℝ) : HasDerivAt (fun t=>(Real.sin (turn t))^2) (g v) v := by
    have h := ((turn_smooth 1).differentiable (by norm_num) v).hasDerivAt
    convert (h.sin.pow 2) using 1 <;> simp [g] <;> ring
  have c : Continuous g :=
    (((continuous_const.mul (Real.continuous_sin.comp (turn_smooth 1).continuous)).mul (Real.continuous_cos.comp (turn_smooth 1).continuous)).mul
      ((turn_smooth 1).continuous_deriv (by norm_num)))
  have E := physical_flat_integral turn g (turn_low 0 (by norm_num)) (turn_high 1 (by norm_num)) dg c
  simp_rw [density_computed,intervalIntegral.integral_const_mul]
  rw [intervalIntegral.integral_mul_const,intervalIntegral.integral_const_mul]
  simpa [g,intervalIntegral.integral_const] using E

end OM5.BundleProjector
