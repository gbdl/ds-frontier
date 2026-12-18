module
public import OM5.BundleFluxCollapse

/-! Descent, all preimages of the transverse pole, and local behavior of
the global collapsed orbit map. -/
@[expose] public noncomputable section
namespace OM5.BundleFlux
open ModeInventory BundleFluxGravity Real

def sphereSign (g : Generator) (v : SphereCoords) : SphereCoords :=
  if cParity g then ![v 0,v 1,v 2,-v 3,v 4] else v

theorem raw_action (g : Generator) (l : Label) (x : ℝ) (q : Ntorus) :
    raw (changeLabel g l) (nx g x) (torusAction g q)=sphereSign g (raw l x q) := by
  have e := (angular_action g q (center l)).2
  rw [center_action] at e
  simp only [raw,gain_action,defect_action,e,tube_descent]
  funext i;cases g <;> fin_cases i <;> simp [lift5,sphereSign,targetSign,cParity]

theorem norm5_sign (g : Generator) (w : SphereCoords) : norm5 (sphereSign g w)=norm5 w := by
  cases g <;> simp [norm5,sphereSign,cParity,Fin.sum_univ_succ]

theorem local_action (g : Generator) (l : Label) (x : ℝ) (q : Ntorus) :
    localMap (changeLabel g l) (nx g x) (torusAction g q)=sphereSign g (localMap l x q) := by
  funext i;simp only [localMap,raw_action,norm5_sign]
  cases g <;> fin_cases i <;> simp [sphereSign,cParity,localMap] <;> ring

theorem global_action (g : Generator) (x : ℝ) (q : Ntorus) :
    globalMap (nx g x) (torusAction g q)=sphereSign g (globalMap x q) := by
  by_cases e : ∃l,0<gain q l
  · obtain ⟨l,h⟩:=e
    rw [global_active l x q h,global_active (changeLabel g l) _ _ (by rw [gain_action];exact h),local_action]
  · have inactive (l) : gain q l=0 := le_antisymm (le_of_not_gt (fun h=>e ⟨l,h⟩)) (gain_nonneg q l)
    have transformed (l) : gain (torusAction g q) l=0 := by
      obtain ⟨m,hm⟩:=(labelPerm g).surjective l
      change changeLabel g m=l at hm
      rw [←hm,gain_action,inactive]
    rw [global_inactive _ _ inactive,global_inactive _ _ transformed]
    cases g <;> simp [sphereSign,north,cParity]

theorem physical_collapse (g : Generator) (p : Seven) :
    globalMap (coverMap g p 0) (normalCoordinates (coverMap g p))=
      sphereSign g (globalMap (p 0) (normalCoordinates p)) := by
  rw [actual_x,actual_normal_action,global_action]

theorem x_periodic (x : ℝ) (j : ℤ) (q : Ntorus) : globalMap (x+j) q=globalMap x q := by
  have e (l : Label) : raw l (x+j) q=raw l x q := by simp only [raw,tube_deck]
  have f (l : Label) : localMap l (x+j) q=localMap l x q := by funext i;simp only [localMap,e]
  simp only [globalMap,f]

theorem local_south (l : Label) (x : ℝ) (q : Ntorus) (h : 0<gain q l) :
    localMap l x q=south ↔ q=center l := by
  constructor
  · intro e
    have nz := (norm5_pos (raw_nonzero l x q)).ne'
    have zero : tubeFrame l x (sines q (center l))=0 := by
      funext i
      have hh : (gain q l*tubeFrame l x (sines q (center l)) i)/norm5 (raw l x q)=0 := by
        fin_cases i <;> first | exact congrFun e 0 | exact congrFun e 1 | exact congrFun e 2 | exact congrFun e 3
      exact (mul_eq_zero.mp ((div_eq_zero_iff.mp hh).resolve_right nz)).resolve_left h.ne'
    exact sines_unique _ _ (gain_small q l h) ((frame_zero ..).mp zero)
  · rintro rfl; exact local_center ..

theorem global_south (x : ℝ) (q : Ntorus) : globalMap x q=south ↔ q∈Set.range center := by
  constructor
  · intro h
    by_cases e : ∃ l,0<gain q l
    · obtain ⟨l,pos⟩:=e
      rw [global_active l x q pos] at h
      exact ⟨l,((local_south l x q pos).mp h).symm⟩
    · rw [global_inactive x q (fun l=>le_antisymm (le_of_not_gt (fun z=>e ⟨l,z⟩)) (gain_nonneg ..))] at h
      have := congrFun h 4;norm_num [north,south] at this
  · rintro ⟨l,rfl⟩; exact global_center ..

end OM5.BundleFlux
