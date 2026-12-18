module
public import OM5.PhysicalWall
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Analysis.SpecialFunctions.SmoothTransition

/-! Explicit unitary transport on the cut wall torus. The logarithmic
derivatives below are taken in a fixed basis before conjugating into the
instantaneous projector basis. -/
@[expose] public noncomputable section
namespace OM5.BundleProjector
open Matrix PhysicalWall
set_option backward.isDefEq.respectTransparency false
open scoped Matrix ComplexConjugate
abbrev M := Matrix (Fin 3) (Fin 3) ℂ

def Jet (A : ℝ → M) (dA : M) (x : ℝ) :=
  ∀ i j, HasDerivAt (fun t=>A t i j) (dA i j) x

def dm (A : ℝ → M) (x : ℝ) : M := fun i j=>deriv (fun t=>A t i j) x

theorem Jet.value {A : ℝ→M} {D : M} {x : ℝ} (h : Jet A D x) : dm A x=D := by
  ext i j; exact (h i j).deriv

theorem Jet.mul {A B : ℝ→M} {D E : M} {x : ℝ} (h : Jet A D x) (k : Jet B E x) :
    Jet (fun t=>A t*B t) (D*B x+A x*E) x := by
  intro i j
  simpa only [Matrix.mul_apply,Matrix.add_apply,Finset.sum_add_distrib,Pi.mul_apply] using!
    HasDerivAt.fun_sum (u:=Finset.univ) (fun l _=>(h i l).mul (k l j))

theorem jet_const (A : M) (x : ℝ) : Jet (fun _=>A) 0 x := fun i j=>hasDerivAt_const _ _

def κ : ℂ := 2*Real.pi/3
def phase (b : ℂ) (t : ℝ) := Complex.exp (b*t)
theorem phase_jet (b : ℂ) (t : ℝ) : HasDerivAt (phase b) (phase b t*b) t := by
  have h : HasDerivAt (fun t : ℝ => (t:ℂ)) (1:ℂ) t := by
    simpa using! (hasDerivAt_id' t).ofReal_comp
  change HasDerivAt (fun y : ℝ=>Complex.exp (b*y)) _ t
  simpa [phase,mul_one] using! (h.const_mul b).cexp

theorem phase_add (b : ℂ) (x y : ℝ) : phase b (x+y)=phase b x*phase b y := by
  simp [phase,mul_add,Complex.exp_add]

theorem phase_cancel (b : ℂ) (x : ℝ) : phase b x*phase (-b) x=1 := by
  simp [phase,←Complex.exp_add]

def rot (c s : ℂ) : M := !![c,-s,0;s,c,0;0,0,1]
def R (v : ℝ) := rot (Real.cos v) (Real.sin v)
def Ri (v : ℝ) := rot (Real.cos v) (-(Real.sin v):ℝ)
def Y (b : ℂ) (u : ℝ) : M := diagonal ![1,phase b u,1]
def iu : ℂ := Complex.I*κ
def frame (u v : ℝ) := Y iu u*R v
def inverseFrame (u v : ℝ) := Ri v*Y (-iu) u

private theorem trigsq (v : ℝ) : ((Real.sin v:ℝ):ℂ)^2+((Real.cos v:ℝ):ℂ)^2=1 := by
  exact_mod_cast Real.sin_sq_add_cos_sq v

private theorem rot_cancel (v : ℝ) : R v*Ri v=1 ∧ Ri v*R v=1 := by
  constructor <;> ext i j <;> fin_cases i <;> fin_cases j <;>
    simp [R,Ri,rot,Matrix.mul_apply,Fin.sum_univ_succ,Matrix.one_apply,-Complex.ofReal_sin,-Complex.ofReal_cos] <;>
    first | (solve | ring) | linear_combination trigsq v

private theorem y_cancel (b : ℂ) (u : ℝ) : Y b u*Y (-b) u=1 := by
  simp only [Y,diagonal_mul_diagonal,←diagonal_one]
  congr 1; funext i; fin_cases i <;> simp [phase_cancel]

theorem frame_inverse (u v : ℝ) : frame u v*inverseFrame u v=1 ∧ inverseFrame u v*frame u v=1 := by
  constructor
  · calc _ = Y iu u*(R v*Ri v)*Y (-iu) u := by simp [frame,inverseFrame,mul_assoc]
         _ = 1 := by rw [(rot_cancel v).1,mul_one,y_cancel]
  · calc _ = Ri v*(Y (-iu) u*Y iu u)*R v := by simp [frame,inverseFrame,mul_assoc]
         _ = 1 := by rw [show Y (-iu) u*Y iu u=1 by simpa using y_cancel (-iu) u, mul_one,(rot_cancel v).2]

def tangentV : M := !![0,-1,0;1,0,0;0,0,0]
def tangentU (v : ℝ) : M :=
  let c : ℂ := Real.cos v
  let s : ℂ := Real.sin v
  !![iu*s^2,iu*s*c,0;iu*s*c,iu*c^2,0;0,0,0]

private theorem jetR (v : ℝ) : Jet R (R v*tangentV) v := by
  have c := (Real.hasDerivAt_cos v).ofReal_comp
  have s := (Real.hasDerivAt_sin v).ofReal_comp
  intro i j; fin_cases i <;> fin_cases j <;>
    simp [R,rot,tangentV,Matrix.mul_apply,Fin.sum_univ_succ] <;>
    first | simpa using! c | simpa using! s | simpa using! s.fun_neg | exact hasDerivAt_const _ _

theorem jetY (b : ℂ) (u : ℝ) : Jet (Y b) (Y b u*diagonal ![0,b,0]) u := by
  intro i j; fin_cases i <;> fin_cases j <;>
    simp [Y,diagonal_mul_diagonal,Matrix.diagonal_apply] <;> first | exact phase_jet _ _ | exact hasDerivAt_const _ _

theorem frame_v (u v : ℝ) : Jet (frame u) (frame u v*tangentV) v := by
  change Jet (fun t=>Y iu u * R t) _ v
  simpa only [frame,zero_mul,zero_add,mul_assoc] using (jet_const (Y iu u) v).mul (jetR v)

theorem frame_u (u v : ℝ) : Jet (fun t=>frame t v) (frame u v*tangentU v) u := by
  have j := (jetY iu u).mul (jet_const (R v) u)
  have eq : (diagonal ![0,iu,0] : M)*R v=R v*tangentU v := by
    ext i k; fin_cases i <;> fin_cases k <;>
      simp [R,rot,tangentU,Matrix.mul_apply,Fin.sum_univ_succ,Matrix.diagonal_apply,-Complex.ofReal_sin,-Complex.ofReal_cos] <;>
      first | (solve | ring) | linear_combination -iu*(Real.sin v:ℝ)*(trigsq v) | linear_combination -iu*(Real.cos v:ℝ)*(trigsq v)
  simpa only [frame,mul_zero,add_zero,mul_assoc,eq] using j

end OM5.BundleProjector
