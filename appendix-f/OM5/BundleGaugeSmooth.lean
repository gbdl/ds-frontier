module
public import OM5.BundleGaugeClutchClass

/-! Interfaces using ordinary jointly smooth matrix paths and global
group-valued gauges on T³. The gauge-change formula applies to the full
Hermitian CS form with its derivative term. -/
@[expose] public noncomputable section
namespace OM5.BundleGaugeChange
open Matrix BundleFrame BundleGaugeCS
open BundleProjector (Cube e)
open BundleGaugeClutch (Torus)
set_option backward.isDefEq.respectTransparency false
variable {N : Type*} [Fintype N] [DecidableEq N]

def gaugePath (G : ℝ→Transport N) (hg : ∀t,TorusGauge (G t))
    (c : ∀i j,ContDiff ℝ 2 (fun z:ℝ×Cube=>(G z.1).val z.2 i j))
    (d : ∀i j,ContDiff ℝ 2 (fun z:ℝ×Cube=>(G z.1).inv z.2 i j)) : GaugePath N where
  frame := G
  glued := hg
  inverseRegular t i j := (d i j).comp (contDiff_const.prodMk contDiff_id)
  logs i a b := by
    let F (j : N) := fun z:ℝ×Cube=>(G z.1).val z.2 j b
    have jet (j : N) (z : ℝ×Cube) : D i (G z.1).val z.2 j b=fderiv ℝ (F j) z (0,e i) := by
      let map' : Cube →L[ℝ] (ℝ×Cube) := (0:Cube →L[ℝ] ℝ).prod (ContinuousLinearMap.id ℝ Cube)
      have ev : HasFDerivAt (fun x:Cube=>(z.1,x)) map' z.2 :=
        (hasFDerivAt_const z.1 _).prodMk (hasFDerivAt_id _)
      have eq := ((c j b).differentiable (by norm_num) z).hasFDerivAt.comp z.2 ev
      exact congrArg (fun m:Cube →L[ℝ] ℂ=>m (e i)) eq.fderiv
    have reg (j : N) : ContDiff ℝ 1 (fun z:ℝ×Cube=>fderiv ℝ (F j) z (0,e i)) :=
      ((c j b).fderiv_right (by norm_num)).clm_apply contDiff_const
    simp only [L,Matrix.mul_apply,jet]
    exact ContDiff.sum (s:=Finset.univ) (fun j _=>((d a j).of_le (by norm_num : (1:WithTop ℕ∞)≤2)).mul (reg j))

def hermitian (g : Transport N) (p : Cube) :=
  (1/(48*(Real.pi:ℂ)^2))*(component g p 0 1 2+component g p 1 2 0+component g p 2 0 1)

theorem ordinary_form (g : Transport N) : integral (hermitian g)=cs g := by
  have pt (p : Cube) : hermitian g p=(-(1:ℂ)/(48*(Real.pi:ℂ)^2))*cubic g p := by
    simp only [hermitian,component_value]
    rw [cyclic (R g 0 p),cyclic (R g 1 p),cyclic (R g 0 p)]
    unfold cubic;ring
  unfold cs integral
  simp_rw [pt,intervalIntegral.integral_const_mul]

/-- A smooth matrix presentation of a global gauge with specified
structure group and representation. It gives an actual clutching atlas. -/
structure Presented (G : Type*) [Group G] [TopologicalSpace G] (N : Type*) [Fintype N] [DecidableEq N] where
  representation : G→*Matrix.unitaryGroup N ℂ
  continuous_rep : Continuous representation
  gauge : C(Torus,G)
  frame : Transport N
  represents : ∀p,frame.val p=(representation (gauge (fun i=>(p i:UnitAddCircle)))).val

theorem presented_periodic {G : Type*} [Group G] [TopologicalSpace G] (P : Presented G N) :
    Periodic P.frame := by
  intro i p
  rw [P.represents,P.represents]
  congr 3
  funext j;by_cases h : j=i
  · subst j;simp [e,AddCircle.coe_add]
  · simp [e,Pi.single_eq_of_ne h]

def presentedAtlas {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G]
    (P : Presented G N) := BundleGaugeClutch.atlas P.gauge

theorem global_frame_phase {G : Type*} [Group G] [TopologicalSpace G] (P : Presented G BundleFrame.Cubic.Index)
    (C : BundleGaugeClutch.IntegralComparison 1 P.frame) :
    integral (hermitian (compose P.frame V))= -(1/3:ℂ)+(C.characteristic BundleGaugeClutch.closedCube:ℂ) ∧
      ((integral (hermitian (compose P.frame V))).re:UnitAddCircle)=((-(1/3:ℝ)):UnitAddCircle) := by
  rw [ordinary_form];exact BundleGaugeClutch.wall_characteristic _ (presented_periodic P) C

end OM5.BundleGaugeChange
