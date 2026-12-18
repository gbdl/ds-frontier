module
public import OM5.BundleFluxCocycle
public import Mathlib.Analysis.SpecialFunctions.Complex.Circle

/-! Periodic angular and transverse coordinates on the actual normal torus.
The nonnegative deficit records distance from each orbit center and the sine
coordinates give four oriented coordinates near that center. -/
@[expose] public noncomputable section
namespace OM5.BundleFlux
open ModeInventory BundleFluxGravity Real
abbrev Ntorus := Fin 4→UnitAddCircle

def phase (q : UnitAddCircle) : ℂ := AddCircle.toCircle q
def tc (q : UnitAddCircle) : ℝ := (phase q).re
def ts (q : UnitAddCircle) : ℝ := (phase q).im
theorem phase_coordinates (t : ℝ) : tc (t:UnitAddCircle)=phaseC t ∧ ts (t:UnitAddCircle)=phaseS t := by
  simp only [tc,ts,phase,AddCircle.toCircle_apply_mk,Circle.coe_exp,div_one,Complex.exp_ofReal_mul_I_re,Complex.exp_ofReal_mul_I_im,phaseC,phaseS,and_self]

theorem angle_identities (t : UnitAddCircle) :
    tc (-t)=tc t ∧ ts (-t)= -ts t ∧ tc t^2+ts t^2=1 := by
  obtain ⟨x,h,rfl⟩:=AddCircle.eq_coe_Ico t
  change tc ((-x:ℝ):UnitAddCircle)=_ ∧ ts ((-x:ℝ):UnitAddCircle)=_ ∧ _
  rw [(phase_coordinates _).1,(phase_coordinates _).2,(phase_coordinates _).1,(phase_coordinates _).2]
  simp [phaseC,phaseS,mul_neg,add_comm,sin_sq_add_cos_sq]

theorem zero_angle (t : UnitAddCircle) : tc t=1 ↔ t=0 := by
  constructor
  · intro h
    have k:= (angle_identities t).2.2
    have im : ts t=0 := by rw [h] at k; nlinarith
    apply AddCircle.injective_toCircle (by norm_num : (1:ℝ)≠0)
    apply Subtype.ext
    apply Complex.ext
    · simpa [tc,phase] using h
    · simpa [ts,phase] using im
  · rintro rfl;simp [tc,phase]

@[fun_prop] theorem continuous_tc : Continuous tc := by unfold tc phase;fun_prop
@[fun_prop] theorem continuous_ts : Continuous ts := by unfold ts phase;fun_prop

def center (l : Label) : Ntorus := fun i=>(angle (mark l i):UnitAddCircle)
theorem center_injective : Function.Injective center := by
  intro l m h
  apply mark_injective
  funext i
  have mem (q : ZMod 8) : angle q∈Set.Ico 0 (0+(1:ℝ)) := by
    have b := ZMod.val_lt q
    unfold angle
    constructor
    · positivity
    · have e : (q.val:ℝ)<8 := by exact_mod_cast b
      linarith only [e]
  have e := (AddCircle.coe_eq_coe_iff_of_mem_Ico (mem _) (mem _)).mp (congrFun h i)
  unfold angle at e
  apply ZMod.val_injective
  exact_mod_cast (by linarith only [e] : ((mark l i).val:ℝ)=(mark m i).val)

def torusAction (g : Generator) (q : Ntorus) : Ntorus := match g with
  | .a=> ![-q 0,q 1,-q 2+halfTurn,q 3]
  | .b=> ![q 0,-q 1,-q 2,q 3]
  | .p=> ![q 0,q 1,q 2,-q 3]
  | .omega=> ![q 0+halfTurn,q 1+halfTurn,q 2+halfTurn,halfTurn-q 3]

theorem actual_normal_action (g : Generator) (p : Seven) :
    normalCoordinates (coverMap g p)=torusAction g (normalCoordinates p) := by
  cases g <;> funext i <;> fin_cases i <;> rfl

theorem center_action (g : Generator) (l : Label) : torusAction g (center l)=center (changeLabel g l) := by
  have e (m : Label) : normalCoordinates (onWallCycle 0 0 0 m)=center m := by funext i;fin_cases i <;> rfl
  rw [←e l,←actual_normal_action,ambient_orbit,e]

def deficit (q m : Ntorus) : ℝ := ∑i,(1-tc (q i-m i))
def sines (q m : Ntorus) : Four := fun i=>ts (q i-m i)

theorem deficit_nonneg (q m : Ntorus) : 0≤deficit q m := by
  apply Finset.sum_nonneg
  intro i _
  have e:=(angle_identities (q i-m i)).2.2
  nlinarith only [e,sq_nonneg (ts (q i-m i)),sq_nonneg (tc (q i-m i)-1)]

theorem deficit_zero (q m : Ntorus) : deficit q m=0 ↔ q=m := by
  have z (i : Fin 4) : 0≤1-tc (q i-m i) := by
    nlinarith only [(angle_identities (q i-m i)).2.2,sq_nonneg (ts (q i-m i)),sq_nonneg (tc (q i-m i)-1)]
  constructor
  · intro h; funext i
    apply sub_eq_zero.mp
    apply (zero_angle _).mp
    have b := Finset.single_le_sum (fun j _=>z j) (Finset.mem_univ i)
    change 1-tc (q i-m i)≤deficit q m at b
    linarith only [h,b,z i]
  · rintro rfl; simp [deficit,tc,phase]

/-- In the region used for an active tube, vanishing sine coordinates
force equality to the center. -/
theorem sines_unique (q m : Ntorus) (h : deficit q m<1) (e : sines q m=0) : q=m := by
  funext i
  apply sub_eq_zero.mp
  apply (zero_angle _).mp
  have z (j : Fin 4) : 0≤1-tc (q j-m j) := by
    nlinarith only [(angle_identities (q j-m j)).2.2,sq_nonneg (ts (q j-m j)),sq_nonneg (tc (q j-m j)-1)]
  have b := Finset.single_le_sum (fun j _=>z j) (Finset.mem_univ i)
  change 1-tc (q i-m i)≤deficit q m at b
  have se : ts (q i-m i)=0 := congrFun e i
  have u := (angle_identities (q i-m i)).2.2
  rw [se] at u
  have pos : 0<tc (q i-m i) := by linarith only [h,b]
  nlinarith only [u,pos]

theorem angular_action (g : Generator) (q m : Ntorus) :
    deficit (torusAction g q) (torusAction g m)=deficit q m ∧
    sines (torusAction g q) (torusAction g m)=nSign g (sines q m) := by
  have neg (a b : UnitAddCircle) : -a- -b= -(a-b) := by abel
  have refl (a b : UnitAddCircle) : halfTurn-a-(halfTurn-b)= -(a-b) := by abel
  constructor
  · apply Finset.sum_congr rfl;intro i _
    cases g <;> fin_cases i <;> simp [torusAction,neg,refl,(angle_identities _).1] <;> exact (by simpa using (angle_identities (_-_)).1)
  · funext i;cases g <;> fin_cases i <;> simp [torusAction,sines,nSign,neg,refl,(angle_identities _).2.1] <;> exact (by simpa using (angle_identities (_-_)).2.1)

@[fun_prop] theorem continuous_deficit (m : Ntorus) : Continuous (fun q=>deficit q m) := by unfold deficit;fun_prop
@[fun_prop] theorem continuous_sines (m : Ntorus) : Continuous (fun q=>sines q m) := by unfold sines;fun_prop

end OM5.BundleFlux
