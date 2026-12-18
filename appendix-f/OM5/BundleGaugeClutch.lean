module
public import OM5.BundleGaugeHomotopy
public import OM5.BundleAtlas
public import OM5.BundleCurvature

/-! The gauge clutch over T³ × S¹. In the displayed cut its connection
interpolates from zero to the gauge transform of zero. The integral of the
curvature polynomial on the closed four-torus is the winding of the gauge. -/
@[expose] public noncomputable section
namespace OM5.BundleGaugeClutch
open BundleFrame BundleGaugeCS BundleGaugeChange Matrix
open BundleProjector (Cube e)
open BundleAtlas (jump jump_self jump_add jump_cont cut avoids)
open BundleFilling (taper)
set_option backward.isDefEq.respectTransparency false

abbrev Torus := Fin 3→UnitAddCircle
abbrev Base := Torus×UnitAddCircle

variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G]

def change (g : C(Torus,G)) (i j : ℝ) (b : Base) (h : G) := (g b.1)^jump i j b.2*h

/-- A principal G-bundle atlas glued around the fourth coordinate by g.
The first three coordinates form the gauge's domain. -/
def atlas (g : C(Torus,G)) : FiberBundleCore ℝ Base G where
  baseSet i := {b | b.2≠(i:UnitAddCircle)}
  isOpen_baseSet i := isOpen_ne_fun continuous_snd continuous_const
  indexAt b := cut b.2
  mem_baseSet_at b := avoids b.2
  coordChange := change g
  coordChange_self i b _ h := by simp [change,jump_self]
  coordChange_comp i j k b _ h := by simp only [change,←mul_assoc,←zpow_add,jump_add]
  continuousOn_coordChange i j := by
    rintro ⟨b,h⟩ ⟨hi,hj⟩
    let Y := fun z:Base×G=>z.1.2
    have y : ContinuousAt Y (b,h) := (continuous_snd.comp continuous_fst).continuousAt
    have j0 : ContinuousAt (jump i j) (Y (b,h)) := jump_cont i j b.2 hi.1 hi.2
    have jc := j0.comp (f:=Y) y
    have locally : ∀ᶠ z in nhds (b,h), jump i j (Y z)=jump i j b.2 :=
      jc.tendsto ((isOpen_discrete ({jump i j b.2}:Set ℤ)).mem_nhds (Set.mem_singleton _))
    apply ContinuousAt.continuousWithinAt
    have c : Continuous (fun z:Base×G=>g z.1.1^jump i j b.2*z.2) :=
      ((g.continuous.comp (continuous_fst.comp continuous_fst)).zpow _).mul continuous_snd
    exact c.continuousAt.congr (locally.mono (fun z hz=>by simp [change,show jump i j z.1.2=jump i j b.2 from hz]))

theorem principal (g : C(Torus,G)) (i j : ℝ) (b : Base) (a h : G) :
    (atlas g).coordChange i j b (a*h)=(atlas g).coordChange i j b a*h := (mul_assoc ..).symm

variable {N : Type*} [Fintype N] [DecidableEq N]

/-- Minus the right logarithmic derivative times a smooth switch. -/
def B (g : Transport N) (r : ℝ) (i : Fin 3) (p : Cube) : Mat N := (-(taper r:ℂ)) • R g i p
def normal (g : Transport N) (r : ℝ) (i : Fin 3) (p : Cube) : Mat N :=
  fun a b=>deriv (fun t:ℝ=>B g t i p a b) r
def tangent (g : Transport N) (r : ℝ) (i j : Fin 3) (p : Cube) :=
  D i (B g r j) p-D j (B g r i) p+BundleFrame.comm (B g r i p) (B g r j p)

theorem ends (g : Transport N) (i : Fin 3) (p : Cube) :
    B g 0 i p=0 ∧ B g 1 i p= -R g i p := by
  simp [B,BundleFilling.inside 0 (by norm_num),BundleFilling.outside 1 (by norm_num)]

theorem normal_value (g : Transport N) (r : ℝ) (i : Fin 3) (p : Cube) :
    normal g r i p= (-((deriv taper r:ℝ):ℂ)) • R g i p := by
  ext a b
  exact ((((BundleFilling.smooth 1).differentiable (by norm_num) r).hasDerivAt.ofReal_comp).neg.mul_const _).deriv

theorem tangent_value (g : Transport N) (r : ℝ) (i j : Fin 3) (p : Cube) :
    tangent g r i j p=((taper r:ℂ)^2-(taper r:ℂ)) • BundleFrame.comm (R g i p) (R g j p) := by
  have d (a b : Fin 3) : D a (B g r b) p= (-(taper r:ℂ)) • D a (R g b) p := by
    ext k l
    change fderiv ℝ (fun x=>(-(taper r:ℂ))*R g b x k l) p (e a)=_
    rw [fderiv_const_mul (((smooth_R g b) k l).differentiable (by norm_num) p)]
    rfl
  simp only [tangent,d,←smul_sub,maurer_cartan,B,BundleFrame.comm,Matrix.smul_mul,Matrix.mul_smul,smul_smul,←smul_sub]
  rw [←add_smul];congr 1;ring

def radialWeight (r : ℝ) := deriv taper r*(6*(taper r-(taper r)^2))

/-- Coefficient in the r,u,v,σ orientation. The factor of two is from
the two equal contributions of each complementary pair in Tr(F ∧ F). -/
def density (g : Transport N) (p : Cube) (r : ℝ) :=
  (-1/(48*(Real.pi:ℂ)^2))*2*((normal g r 0 p*tangent g r 1 2 p).trace+
    (normal g r 1 p*tangent g r 2 0 p).trace+(normal g r 2 p*tangent g r 0 1 p).trace)

theorem curvature (g : Transport N) (p : Cube) (r : ℝ) :
    density g p r=(radialWeight r:ℂ)*((-1/(48*(Real.pi:ℂ)^2))*cubic g p) := by
  simp only [density,normal_value,tangent_value,Matrix.smul_mul,Matrix.mul_smul,Matrix.trace_smul,smul_eq_mul]
  change _*2*((_*(_*tr3 _ _ _))+(_*(_*tr3 _ _ _))+(_*(_*tr3 _ _ _)))=_
  rw [cyclic (R g 0 p) (R g 1 p) (R g 2 p),←cyclic (R g 2 p) (R g 0 p) (R g 1 p)]
  unfold radialWeight cubic;push_cast;ring

theorem integral_curvature (g : Transport N) :
    integral (fun p=>∫r in (0:ℝ)..1,density g p r)=cs g := by
  have w : (∫r in (0:ℝ)..1,(radialWeight r:ℂ))=1 := by
    rw [intervalIntegral.integral_ofReal]
    exact_mod_cast (BundleFilling.profile_integral taper (BundleFilling.smooth 1)
      (BundleFilling.inside 0 (by norm_num)) (BundleFilling.outside 1 (by norm_num)))
  simp_rw [curvature,intervalIntegral.integral_mul_const,w,one_mul]
  simp only [integral,cs,intervalIntegral.integral_const_mul]

end OM5.BundleGaugeClutch
