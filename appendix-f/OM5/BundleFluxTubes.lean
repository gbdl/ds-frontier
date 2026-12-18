module
public import OM5.BundleFluxTorus

/-! Continuous disjoint tube cutoffs on the entire normal torus. The
cutoff at a center is positive and equivariant under every glide. -/
@[expose] public noncomputable section
namespace OM5.BundleFlux
open ModeInventory BundleFluxGravity Real

def distanceDefect (q : Ntorus) (l : Label) := deficit q (center l)

def factor (q : Ntorus) (l m : Label) : ℝ :=
  if m=l then 1 else max 0 (distanceDefect q m-distanceDefect q l)

def gain (q : Ntorus) (l : Label) : ℝ :=
  max 0 (1-distanceDefect q l)*(∏ m : Label, factor q l m)

theorem factor_nonneg (q : Ntorus) (l m : Label) : 0≤factor q l m := by
  unfold factor; split <;> positivity

theorem gain_nonneg (q : Ntorus) (l : Label) : 0≤gain q l :=
  mul_nonneg (le_max_left ..) (Finset.prod_nonneg fun _ _=>factor_nonneg ..)

theorem gain_center (l : Label) : 0<gain (center l) l := by
  have z : distanceDefect (center l) l=0 := (deficit_zero ..).mpr rfl
  unfold gain
  rw [z]
  apply mul_pos (by norm_num)
  apply Finset.prod_pos
  intro m _
  unfold factor
  split
  · norm_num
  · rename_i h
    rw [z,sub_zero]
    exact lt_max_of_lt_right (lt_of_le_of_ne (deficit_nonneg ..)
      fun e=>h ((center_injective ((deficit_zero ..).mp e.symm)).symm))

theorem gain_small (q : Ntorus) (l : Label) (h : 0<gain q l) : distanceDefect q l<1 := by
  by_contra! he
  have e : max 0 (1-distanceDefect q l)=0 := max_eq_left (by linarith only [he])
  simp [gain,e] at h

theorem gain_nearest (q : Ntorus) {l m : Label} (h : 0<gain q l) (n : m≠l) :
    distanceDefect q l<distanceDefect q m := by
  by_contra! le
  have e : factor q l m=0 := by simp [factor,n,max_eq_left (sub_nonpos.mpr le)]
  have z : (∏j : Label,factor q l j)=0 := Finset.prod_eq_zero (Finset.mem_univ m) e
  simp [gain,z] at h

theorem gain_unique (q : Ntorus) {l m : Label} (h : 0<gain q l) (k : 0<gain q m) : l=m := by
  by_contra n
  exact (lt_asymm (gain_nearest q h (Ne.symm n)) (gain_nearest q k n))

def labelPerm (g : Generator) : Equiv.Perm Label where
  toFun := changeLabel g
  invFun := changeLabel g
  left_inv := by cases g <;> decide +revert
  right_inv := by cases g <;> decide +revert

theorem defect_action (g : Generator) (q : Ntorus) (l : Label) :
    distanceDefect (torusAction g q) (changeLabel g l)=distanceDefect q l := by
  rw [distanceDefect,←center_action,(angular_action ..).1];rfl

theorem gain_action (g : Generator) (q : Ntorus) (l : Label) :
    gain (torusAction g q) (changeLabel g l)=gain q l := by
  have h (m : Label) : factor (torusAction g q) (changeLabel g l) (changeLabel g m)=factor q l m := by
    unfold factor
    have eq : (changeLabel g m=changeLabel g l) ↔ m=l := (labelPerm g).injective.eq_iff
    simp only [defect_action,eq]
  unfold gain
  rw [defect_action,←Equiv.prod_comp (labelPerm g) (factor (torusAction g q) (changeLabel g l))]
  congr 1
  exact Finset.prod_congr rfl (fun m _=>h m)

@[fun_prop] theorem continuous_gain (l : Label) : Continuous (fun q=>gain q l) := by
  have c (m) : Continuous (fun q=>factor q l m) := by
    unfold factor
    split
    · exact continuous_const
    · unfold distanceDefect;fun_prop
  unfold gain distanceDefect;fun_prop

end OM5.BundleFlux
