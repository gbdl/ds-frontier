module
public import OM5.BundleFluxTubes

/-! A single continuous S⁴-valued map on the whole normal torus with
base coordinate x. The gluing uses finite continuous expressions, including
at the boundary of every tube. -/
@[expose] public noncomputable section
namespace OM5.BundleFlux
open ModeInventory BundleFluxGravity Real

def lift5 (v : Four) (a : ℝ) : SphereCoords := ![v 0,v 1,v 2,v 3,a]
def norm5 (w : SphereCoords) := sqrt (∑i,w i^2)
def raw (l : Label) (x : ℝ) (q : Ntorus) : SphereCoords :=
  lift5 (gain q l • tubeFrame l x (sines q (center l))) (distanceDefect q l-gain q l)
def localMap (l : Label) (x : ℝ) (q : Ntorus) : SphereCoords := fun i=>raw l x q i/norm5 (raw l x q)

theorem frame_zero (l : Label) (x : ℝ) (v : Four) : tubeFrame l x v=0 ↔ v=0 := by
  constructor
  · intro e
    have h:=frame_radius l x v
    simp [radiusSq,e] at h
    funext i
    apply sq_eq_zero_iff.mp
    exact le_antisymm ((Finset.single_le_sum (fun j _=>sq_nonneg (v j)) (Finset.mem_univ i)).trans h.ge)
      (sq_nonneg _)
  · rintro rfl; funext i; unfold tubeFrame; split <;> fin_cases i <;> simp [nrot,nSign]

theorem norm5_pos {w : SphereCoords} (h : w≠0) : 0<norm5 w := by
  apply sqrt_pos.mpr
  by_contra! le
  apply h; funext i
  apply sq_eq_zero_iff.mp
  exact le_antisymm ((Finset.single_le_sum (fun j _=>sq_nonneg (w j)) (Finset.mem_univ i)).trans le)
    (sq_nonneg _)

theorem raw_nonzero (l : Label) (x : ℝ) (q : Ntorus) : raw l x q≠0 := by
  intro e
  have z : distanceDefect q l-gain q l=0 := congrFun e 4
  by_cases h : gain q l=0
  · have eq := (deficit_zero q (center l)).mp (by change distanceDefect q l=0; linarith)
    subst q
    exact (gain_center l).ne' h
  · have pos := lt_of_le_of_ne (gain_nonneg q l) (Ne.symm h)
    have v : tubeFrame l x (sines q (center l))=0 := by
      funext i
      have t : gain q l*tubeFrame l x (sines q (center l)) i=0 := by
        fin_cases i <;> first | exact congrFun e 0 | exact congrFun e 1 | exact congrFun e 2 | exact congrFun e 3
      exact (mul_eq_zero.mp t).resolve_left h
    have eq := sines_unique q (center l) (gain_small q l pos) ((frame_zero ..).mp v)
    have d := (deficit_zero q (center l)).mpr eq
    change distanceDefect q l=0 at d
    exact h (by linarith only [d,z])

theorem local_sphere (l : Label) (x : ℝ) (q : Ntorus) : ∑i,localMap l x q i^2=1 := by
  have pos := norm5_pos (raw_nonzero l x q)
  simp only [localMap,div_pow,←Finset.sum_div]
  have e : norm5 (raw l x q)^2=∑i,raw l x q i^2 := sq_sqrt (Finset.sum_nonneg (fun _ _=>sq_nonneg _))
  rw [←e,div_self (pow_ne_zero _ pos.ne')]

theorem local_outside (l : Label) (x : ℝ) (q : Ntorus) (h : gain q l=0) : localMap l x q=north := by
  have ne : q≠center l := fun e=> (gain_center l).ne' (e ▸ h)
  have dp : 0<distanceDefect q l := lt_of_le_of_ne (deficit_nonneg ..) (fun e=>ne ((deficit_zero ..).mp e.symm))
  funext i;fin_cases i <;> simp [localMap,raw,h,norm5,lift5,north,Fin.sum_univ_succ,dp.le,dp.ne']

theorem local_center (l : Label) (x : ℝ) : localMap l x (center l)=south := by
  have d : distanceDefect (center l) l=0 := (deficit_zero ..).mpr rfl
  have s : sines (center l) (center l)=0 := by funext i;simp [sines,ts,phase]
  have g:=gain_center l
  funext i;fin_cases i <;> simp [localMap,raw,d,s,(frame_zero l x 0).mpr rfl,norm5,lift5,south,
    Fin.sum_univ_succ,g.le,g.ne']

def globalMap (x : ℝ) (q : Ntorus) : SphereCoords := north+∑l,(localMap l x q-north)

theorem global_active (l : Label) (x : ℝ) (q : Ntorus) (h : 0<gain q l) :
    globalMap x q=localMap l x q := by
  unfold globalMap
  rw [Finset.sum_eq_single l]
  · abel
  · intro m _ n
    have z : gain q m=0 := le_antisymm (le_of_not_gt (fun hm=>n (gain_unique q hm h))) (gain_nonneg q m)
    rw [local_outside m x q z,sub_self]
  · simp

theorem global_inactive (x : ℝ) (q : Ntorus) (h : ∀l,gain q l=0) : globalMap x q=north := by
  simp [globalMap,fun l=>local_outside l x q (h l)]

theorem global_sphere (x : ℝ) (q : Ntorus) : ∑i,globalMap x q i^2=1 := by
  by_cases e : ∃l,0<gain q l
  · obtain ⟨l,h⟩:=e;rw [global_active l x q h,local_sphere]
  · rw [global_inactive x q (fun l=>le_antisymm (le_of_not_gt (fun h=>e ⟨l,h⟩)) (gain_nonneg q l))]
    norm_num [north,Fin.sum_univ_succ]

theorem global_center (x : ℝ) (l : Label) : globalMap x (center l)=south := by
  rw [global_active l x _ (gain_center l),local_center]

@[fun_prop] theorem continuous_tubeFrame (l : Label) : Continuous (fun p : ℝ×Four=>tubeFrame l p.1 p.2) := by
  unfold tubeFrame; split <;> unfold nrot <;> try unfold nSign
  all_goals unfold phaseC phaseS;fun_prop

@[fun_prop] theorem continuous_raw (l : Label) : Continuous (fun p : ℝ×Ntorus=>raw l p.1 p.2) := by
  have f : Continuous (fun p : ℝ×Ntorus=>tubeFrame l p.1 (sines p.2 (center l))) :=
    (continuous_tubeFrame l).comp (continuous_fst.prodMk ((continuous_sines _).comp continuous_snd))
  unfold raw lift5 distanceDefect;fun_prop

@[fun_prop] theorem continuous_localMap (l : Label) : Continuous (fun p : ℝ×Ntorus=>localMap l p.1 p.2) := by
  apply continuous_pi;intro i
  apply Continuous.div
  · exact (continuous_apply i).comp (continuous_raw l)
  · unfold norm5;fun_prop
  · intro p; exact (norm5_pos (raw_nonzero l p.1 p.2)).ne'

theorem continuous_globalMap : Continuous (fun p : ℝ×Ntorus=>globalMap p.1 p.2) := by
  unfold globalMap
  exact continuous_const.add (continuous_finsetSum _ (fun l _=>(continuous_localMap l).sub continuous_const))

end OM5.BundleFlux
