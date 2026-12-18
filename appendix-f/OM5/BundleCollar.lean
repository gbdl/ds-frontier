module
public import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
public import Mathlib.LinearAlgebra.Matrix.Trace
public import Mathlib.Tactic

/-! The normalized four-form on the interpolation from zero to a flat
connection in the projector gauge. Matrices and traces are evaluated in
the fundamental representation. -/
@[expose] public noncomputable section
namespace OM5.BundleCollar
open Matrix MeasureTheory
abbrev M := Matrix (Fin 3) (Fin 3) ℂ

def bracket (A B : M) := A*B-B*A

/-- Right logarithmic anti-Hermitian coefficients -dU U⁻¹ written in
terms of the left logarithms L=U⁻¹dU. -/
def rightCoeff (U V X : M) := -(U*X*V)

def tr3 (A B C : M) := (A*bracket B C).trace

theorem cyclic (A B C : M) : tr3 A B C=tr3 C A B := by
  unfold tr3 bracket
  simp only [mul_sub,trace_sub,←mul_assoc]
  rw [trace_mul_cycle A B C,trace_mul_cycle A C B,trace_mul_cycle B A C]

theorem right_trace (U V : M) (inv : V*U=1) (A B C : M) :
    tr3 (rightCoeff U V A) (rightCoeff U V B) (rightCoeff U V C)= -tr3 A B C := by
  have join (X Y : M) : (U*X*V)*(U*Y*V)=U*(X*Y)*V := by
    calc _=U*X*(V*U)*Y*V := by simp only [mul_assoc]
         _=_ := by simp only [inv,mul_one,mul_assoc]
  have tr (X : M) : (U*X*V).trace=X.trace := by rw [trace_mul_cycle,inv,one_mul]
  unfold tr3 bracket rightCoeff
  rw [neg_mul_neg,neg_mul_neg,join,join,neg_mul,mul_sub,join,join,trace_neg,trace_sub,tr,tr,mul_sub,trace_sub]

/-- Curvature of r B along two tangential directions, with the exterior
derivative of the unscaled one-form supplied independently. -/
def tangential (r : ℂ) (B C dB : M) := r • dB+r^2 • bracket B C

theorem flat_scale (r : ℂ) (B C dB : M) (flat : dB+bracket B C=0) :
    tangential r B C dB=(r^2-r) • bracket B C := by
  rw [tangential,eq_neg_of_add_eq_zero_left flat,smul_neg,sub_smul]; abel

/-- Tr(F∧F) on (∂r,∂u,∂v,∂σ). The first three entries of F are its
normal components. The factor of two enumerates the opposite orderings. -/
def fourTrace (Fu Fv Fs Fvs Fsu Fuv : M) :=
  2*((Fu*Fvs).trace+(Fv*Fsu).trace+(Fs*Fuv).trace)

def surfaceDensity (Lu Lv Ls : M) : ℝ :=
  ((-(1:ℂ)/(8*(Real.pi:ℂ)^2))*tr3 Ls Lu Lv).re

def density (r : ℝ) (Bu Bv Bs : M) : ℝ :=
  let t : ℂ := r
  ((-(1:ℂ)/(8*(Real.pi:ℂ)^2))*fourTrace Bu Bv Bs
    ((t^2-t) • bracket Bv Bs) ((t^2-t) • bracket Bs Bu) ((t^2-t) • bracket Bu Bv)).re

theorem factor (U V : M) (inv : V*U=1) (Lu Lv Ls : M) (r : ℝ) :
    density r (rightCoeff U V Lu) (rightCoeff U V Lv) (rightCoeff U V Ls)=
      6*(r-r^2)*surfaceDensity Lu Lv Ls := by
  let a := rightCoeff U V Lu
  let b := rightCoeff U V Lv
  let c := rightCoeff U V Ls
  have x : tr3 a b c= -tr3 Ls Lu Lv := (cyclic a b c).trans (right_trace U V inv Ls Lu Lv)
  have y : tr3 b c a= -tr3 Ls Lu Lv := (cyclic b c a).trans x
  have z : tr3 c a b= -tr3 Ls Lu Lv := right_trace U V inv Ls Lu Lv
  change density r a b c=_
  change (a * bracket b c).trace = _ at x
  change (b * bracket c a).trace = _ at y
  change (c * bracket a b).trace = _ at z
  simp only [density,fourTrace,mul_smul_comm,trace_smul,smul_eq_mul,x,y,z,surfaceDensity]
  push_cast
  have alg (q v : ℂ) : q*(2*((r^2-(r:ℂ))*(-v)+(r^2-(r:ℂ))*(-v)+(r^2-(r:ℂ))*(-v)))=
      ((6*(r-r^2):ℝ):ℂ)*(q*v) := by push_cast; ring
  rw [alg,Complex.re_ofReal_mul]

theorem radial_integral (U V : M) (inv : V*U=1) (Lu Lv Ls : M) :
    (∫r in (0:ℝ)..1,density r (rightCoeff U V Lu) (rightCoeff U V Lv) (rightCoeff U V Ls))=
      surfaceDensity Lu Lv Ls := by
  simp_rw [factor U V inv]
  rw [intervalIntegral.integral_mul_const,intervalIntegral.integral_const_mul,
    intervalIntegral.integral_sub (f:=fun r:ℝ=>r) (g:=fun r:ℝ=>r^2)
      (continuous_id.intervalIntegrable ..) ((continuous_id.pow 2).intervalIntegrable ..),
    integral_id,integral_pow]
  norm_num

end OM5.BundleCollar
