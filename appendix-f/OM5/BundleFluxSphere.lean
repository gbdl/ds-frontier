module
public import OM5.BundleFluxCollapseEquivariant

/-! An explicit radial realization of the boundary of the five-simplex
as the sphere target of the normal orbit map. A single oriented facet
evaluates primitively on the integral fundamental four-cycle. -/
@[expose] public noncomputable section
namespace OM5.BundleFlux
open ModeInventory BundleFluxGravity Real

abbrev SixWeights := Fin 6→ℝ
def hyper (w : SphereCoords) : SixWeights :=
  ![w 3-w 4,-w 3-w 4,w 0,w 1,w 2,-w 0-w 1-w 2+2*w 4]

def unHyper (v : SixWeights) : SphereCoords := ![v 2,v 3,v 4,(v 0-v 1)/2,-(v 0+v 1)/2]

theorem hyper_sum (w : SphereCoords) : ∑i,hyper w i=0 := by simp [hyper,Fin.sum_univ_succ];ring
theorem hyper_inverse (w : SphereCoords) : unHyper (hyper w)=w := by
  funext i;fin_cases i <;> simp [hyper,unHyper] <;> ring
theorem inverse_hyper (v : SixWeights) (h : ∑i,v i=0) : hyper (unHyper v)=v := by
  simp [Fin.sum_univ_succ] at h
  funext i;fin_cases i <;> simp [hyper,unHyper] <;> linarith only [h]

def bottom (v : SixWeights) := Finset.univ.inf' Finset.univ_nonempty v
theorem bottom_attained (v : SixWeights) : ∃i,bottom v=v i := by
  obtain ⟨i,_,e⟩:=Finset.exists_mem_eq_inf' Finset.univ_nonempty v
  exact ⟨i,e⟩

theorem bottom_negative (w : SphereCoords) (h : ∑i,w i^2=1) : bottom (hyper w)<0 := by
  by_contra! ge
  have hp (i) : 0≤hyper w i := ge.trans (Finset.inf'_le _ (Finset.mem_univ i))
  have z : hyper w=0 := by
    funext i
    apply le_antisymm _ (hp i)
    exact (Finset.single_le_sum (fun j _=>hp j) (Finset.mem_univ i)).trans (hyper_sum w).le
  have eq := hyper_inverse w
  rw [z] at eq
  rw [←eq] at h
  norm_num [unHyper,Fin.sum_univ_succ] at h

def bary (w : SphereCoords) : SixWeights := fun i=>
  (hyper w i-bottom (hyper w))/(-6*bottom (hyper w))

def boundary (v : SixWeights) := (∀ i,0≤v i) ∧ (∑i,v i)=1 ∧ ∃i,v i=0

theorem in_boundary (w : SphereCoords) (h : ∑i,w i^2=1) : boundary (bary w) := by
  have neg:=bottom_negative w h
  have pos : 0< -6*bottom (hyper w) := by linarith only [neg]
  constructor
  · intro i; exact div_nonneg (sub_nonneg.mpr (Finset.inf'_le _ (Finset.mem_univ i))) pos.le
  constructor
  · simp only [bary,←Finset.sum_div,Finset.sum_sub_distrib,hyper_sum,Finset.sum_const,Finset.card_univ,
      Fintype.card_fin,nsmul_eq_mul,zero_sub]
    field_simp [neg.ne] <;> norm_num
  · obtain ⟨i,e⟩:=bottom_attained (hyper w)
    exact ⟨i,by simp [bary,e]⟩

theorem sphere_recovered (w : SphereCoords) (h : ∑i,w i^2=1) :
    unHyper (fun i=>bary w i-1/6)=(-6*bottom (hyper w))⁻¹ • w := by
  have ne := (bottom_negative w h).ne
  have e (i : Fin 6) : bary w i-1/6=(-6*bottom (hyper w))⁻¹*hyper w i := by
    unfold bary;field_simp;ring
  rw [show (fun i=>bary w i-1/6)=(fun i=>(-6*bottom (hyper w))⁻¹*hyper w i) from funext e]
  funext i;fin_cases i <;> simp [unHyper,hyper,smul_eq_mul] <;> ring

theorem continuous_bary_on_sphere : ContinuousOn bary {w | (∑i,w i^2)=1} := by
  have cb : Continuous (fun w=>bottom (hyper w)) := by
    unfold bottom
    apply Continuous.finset_inf'_apply
    intro i _
    fin_cases i <;> unfold hyper <;> dsimp <;> fun_prop
  apply continuousOn_pi.mpr
  intro i
  apply ContinuousOn.div
  · exact ((by fin_cases i <;> unfold hyper <;> dsimp <;> fun_prop : Continuous fun w=>hyper w i).sub cb).continuousOn
  · exact (continuous_const.mul cb).continuousOn
  · intro w hw;exact mul_ne_zero (by norm_num) (bottom_negative w hw).ne

def vertexFlip : Equiv.Perm (Fin 6) := Equiv.swap 0 1

theorem angular_reflection (w : SphereCoords) :
    bary (sphereSign .p w)=fun i=>bary w (vertexFlip i) := by
  have e : hyper (sphereSign .p w)=fun i=>hyper w (vertexFlip i) := by
    funext i;fin_cases i <;> simp [hyper,sphereSign,cParity,vertexFlip,Equiv.swap_apply_def]
  have m : bottom (fun i=>hyper w (vertexFlip i))=bottom (hyper w) := by
    apply le_antisymm
    · apply Finset.le_inf';intro i _
      obtain ⟨j,rfl⟩:=vertexFlip.surjective i
      exact Finset.inf'_le _ (Finset.mem_univ j)
    · apply Finset.le_inf';intro j _;exact Finset.inf'_le _ (Finset.mem_univ _)
  funext i;simp [bary,e,m]

/-- Each facet is oriented by its increasing list of five vertices.
A ridge has two missing vertices i<j. The two induced coefficients
come from deleting j in facet i and i in facet j. -/
def simplexCycle (c : Fin 6→ℤ) := ∀i j : Fin 6,i<j→
  (-1:ℤ)^(j.val-1)*c i+(-1:ℤ)^i.val*c j=0

def fundamental (i : Fin 6) : ℤ := (-1)^i.val

theorem fundamental_cycle : simplexCycle fundamental := by
  intro i j h;fin_cases i <;> fin_cases j <;> norm_num [fundamental] at *

theorem all_cycles (c : Fin 6→ℤ) (h : simplexCycle c) : ∀i, c i=c 0*fundamental i := by
  intro i;fin_cases i
  · simp [fundamental]
  all_goals
    first | (have := h 0 1 (by decide);norm_num [fundamental] at *;omega)
          | (have := h 0 2 (by decide);norm_num [fundamental] at *;omega)
          | (have := h 0 3 (by decide);norm_num [fundamental] at *;omega)
          | (have := h 0 4 (by decide);norm_num [fundamental] at *;omega)
          | (have := h 0 5 (by decide);norm_num [fundamental] at *;omega)

def integralSphereValue (c : Fin 6→ℤ) : ℤ := -c 5

theorem primitive_generator : integralSphereValue fundamental=1 ∧
    ∀c,simplexCycle c→∀i,c i=integralSphereValue c*fundamental i := by
  constructor
  · decide
  · intro c h i
    have eq:=all_cycles c h 5
    have e : integralSphereValue c=c 0 := by simp [integralSphereValue,eq,fundamental]
    rw [e,all_cycles c h i]

def centred (v : SixWeights) : SixWeights := fun i=>v i-1/6
def inverseBary (v : SixWeights) : SphereCoords := fun j=> unHyper (centred v) j/norm5 (unHyper (centred v))

theorem centred_sum {v : SixWeights} (h : boundary v) : ∑i,centred v i=0 := by
  simp only [centred,Finset.sum_sub_distrib,h.2.1,Finset.sum_const,Finset.card_univ,Fintype.card_fin,nsmul_eq_mul]
  norm_num

theorem unHyper_nonzero {v : SixWeights} (h : boundary v) : unHyper (centred v)≠0 := by
  intro e
  have h' := inverse_hyper _ (centred_sum h)
  rw [e] at h'
  obtain ⟨i,hi⟩ := h.2.2
  have := congrFun h' i
  fin_cases i <;> norm_num [hyper,centred] at this hi <;> linarith

theorem inverseBary_sphere {v : SixWeights} (h : boundary v) : ∑i,inverseBary v i^2=1 := by
  simp only [inverseBary,div_pow,←Finset.sum_div]
  rw [norm5,Real.sq_sqrt (Finset.sum_nonneg fun i _=>sq_nonneg _), div_self]
  exact (Real.sqrt_pos.mp (norm5_pos (unHyper_nonzero h))).ne'

theorem bary_inverse_right {v : SixWeights} (h : boundary v) : bary (inverseBary v)=v := by
  let n := norm5 (unHyper (centred v))
  have np : 0<n := norm5_pos (unHyper_nonzero h)
  have hyperScale (y : SphereCoords) : hyper (fun i=>y i/n)=fun i=>hyper y i/n := by
    funext i;fin_cases i <;> simp [hyper] <;> ring
  have hv : hyper (inverseBary v)=fun i=>centred v i/n :=
    (hyperScale _).trans (congrArg (fun y : SixWeights=>fun i=>y i/n) (inverse_hyper _ (centred_sum h)))
  have bv : bottom (hyper (inverseBary v))= -(1/6)/n := by
    rw [hv];apply le_antisymm
    · obtain ⟨i,hi⟩ := h.2.2
      exact (Finset.inf'_le _ (Finset.mem_univ i)).trans (by simp [centred,hi])
    · apply Finset.le_inf';intro i _
      exact (div_le_div_iff_of_pos_right np).mpr (by dsimp [centred];linarith only [h.1 i])
  funext i
  rw [bary,bv,hv]
  dsimp [centred];field_simp [np.ne'];ring

theorem bary_inverse_left {w : SphereCoords} (h : ∑i,w i^2=1) : inverseBary (bary w)=w := by
  let k := (-6*bottom (hyper w))⁻¹
  have pos : 0<k := inv_pos.mpr (by linarith only [bottom_negative w h])
  have reconstruct : unHyper (centred (bary w))=k • w := sphere_recovered _ h
  have nz : norm5 (k • w)=k := by
    simp only [norm5,Pi.smul_apply,smul_eq_mul,mul_pow,←Finset.mul_sum,h,mul_one]
    exact Real.sqrt_sq pos.le
  funext i
  simp [inverseBary,reconstruct,nz,Pi.smul_apply,smul_eq_mul,pos.ne']

def sphereHomeomorph : {w : SphereCoords // ∑i,w i^2=1} ≃ₜ {v : SixWeights // boundary v} where
  toFun w := ⟨bary w.1, in_boundary _ w.2⟩
  invFun v := ⟨inverseBary v.1, inverseBary_sphere v.2⟩
  left_inv w := Subtype.ext (bary_inverse_left w.2)
  right_inv v := Subtype.ext (bary_inverse_right v.2)
  continuous_toFun := continuous_bary_on_sphere.domRestrict.subtype_mk _
  continuous_invFun := by
    apply Continuous.subtype_mk
    apply continuous_pi;intro i
    have u : Continuous (fun v : {v : SixWeights // boundary v}=>unHyper (centred v.1)) := by
      have uu : Continuous (fun v : SixWeights=>unHyper (centred v)) := by
        apply continuous_pi;intro i
        fin_cases i <;> unfold unHyper centred <;> dsimp <;> fun_prop
      exact uu.comp continuous_subtype_val
    have n : Continuous norm5 := by unfold norm5;fun_prop
    exact ((continuous_apply i).comp u).div (n.comp u) (fun v=>(norm5_pos (unHyper_nonzero v.2)).ne')

/-- Oriented action on facets of the transposition of vertices 0 and 1.
Deleting either exchanged vertex leaves an order-preserving relabelling;
on every other facet the permutation acts by one transposition. -/
def reorient (c : Fin 6→ℤ) (i : Fin 6) := (if i=0 ∨ i=1 then 1 else -1) * c (vertexFlip i)

theorem facet_sign (c : Fin 6→ℤ) : integralSphereValue (reorient c)= -integralSphereValue c := by
  norm_num [integralSphereValue,reorient,vertexFlip,Equiv.swap_apply_def]

theorem reflection_degree : ∀i,reorient fundamental i= -fundamental i := by
  intro i;fin_cases i <;> norm_num [reorient,fundamental,vertexFlip,Equiv.swap_apply_def]

end OM5.BundleFlux
