module
public import OM5.BundleRelativeSweeps
public import Mathlib.Analysis.SpecialFunctions.SmoothTransition

/-! A smooth reparametrization of z which fixes the ends of each chamber
and is constant on the stated collars. It commutes with all physical
identifications and is homotopic to the identity through such maps.
Pullback gives a relative representative preserving the full collar data. -/
@[expose] public noncomputable section
namespace OM5.BundleRelative
open ModeInventory BundleFlux Real Topology Filter

def profile (k : ℤ) (z : ℝ) := (k:ℝ)/4 + smoothTransition (8*(z-(k:ℝ)/4)-1/2)/4
def wrapped (z : ℝ) := profile ⌊4*z⌋ z

theorem wrapped_period (k : ℤ) (z : ℝ) : wrapped (z+(k:ℝ)/4)=wrapped z+(k:ℝ)/4 := by
  unfold wrapped
  rw [show 4*(z+(k:ℝ)/4)=4*z+k by ring,Int.floor_add_intCast]
  unfold profile
  push_cast
  rw [show z+(k:ℝ)/4-(↑⌊4*z⌋+(k:ℝ))/4=z-↑⌊4*z⌋/4 by ring]
  ring

theorem wrapped_near_zero (z : ℝ) (hz : |z|≤1/16) : wrapped z=0 := by
  obtain ⟨lo,hi⟩:=abs_le.mp hz
  by_cases h : 0≤z
  · have f : ⌊4*z⌋=0 := Int.floor_eq_iff.mpr (by push_cast;constructor <;> linarith)
    unfold wrapped profile;rw [f];push_cast
    rw [smoothTransition.zero_of_nonpos (by linarith : 8*(z-0/4)-1/2≤0)];ring
  · have f : ⌊4*z⌋= -1 := Int.floor_eq_iff.mpr (by push_cast;constructor <;> linarith)
    unfold wrapped profile;rw [f];push_cast
    rw [smoothTransition.one_of_one_le (by linarith : 1≤8*(z-(-1)/4)-1/2)];ring

theorem wrapped_band (k : ℤ) {z : ℝ} (h : |z-(k:ℝ)/4|≤1/16) : wrapped z=(k:ℝ)/4 := by
  have t:=wrapped_period k (z-(k:ℝ)/4)
  rw [sub_add_cancel,wrapped_near_zero _ h,zero_add] at t
  exact t

theorem smooth_wrapped (n : ℕ) : ContDiff ℝ n wrapped := by
  apply contDiff_iff_contDiffAt.mpr
  intro z
  let k:=⌊4*z⌋
  by_cases eq : (k:ℝ)=4*z
  · apply (contDiffAt_const (c := (k:ℝ)/4)).congr_of_eventuallyEq
    have v : |z-(k:ℝ)/4|<1/16 := by rw [eq];rw [show z-4*z/4=0 by ring,abs_zero];norm_num
    filter_upwards [IsOpen.mem_nhds (isOpen_lt (continuous_abs.comp (continuous_id.sub continuous_const))
        continuous_const) v] with y hy
    exact wrapped_band k (le_of_lt hy)
  · have lo : (k:ℝ)<4*z := lt_of_le_of_ne (Int.floor_le _) eq
    have hi : 4*z<(k:ℝ)+1 := Int.lt_floor_add_one _
    have f : ∀ᶠ y in 𝓝 z,⌊4*y⌋=k := by
      filter_upwards [IsOpen.mem_nhds (isOpen_lt continuous_const (continuous_const.mul continuous_id)) lo,
        IsOpen.mem_nhds (isOpen_lt (continuous_const.mul continuous_id) continuous_const) hi] with y hl hh
      exact Int.floor_eq_iff.mpr ⟨hl.le,hh⟩
    have a : ContDiff ℝ n (profile k) := by unfold profile; fun_prop
    apply a.contDiffAt.congr_of_eventuallyEq
    filter_upwards [f] with y hy
    rw [wrapped,hy]

def flatten (z : ℝ) := (wrapped z-wrapped (-z))/2

theorem flatten_neg (z : ℝ) : flatten (-z)= -flatten z := by simp [flatten];ring
theorem flatten_period (k : ℤ) (z : ℝ) : flatten (z+(k:ℝ)/4)=flatten z+(k:ℝ)/4 := by
  have neg : -(z+(k:ℝ)/4)= -z+((-k:ℤ):ℝ)/4 := by push_cast;ring
  unfold flatten
  rw [neg,wrapped_period k z,wrapped_period (-k) (-z),Int.cast_neg]
  ring

theorem flatten_band (k : ℤ) {z : ℝ} (h : |z-(k:ℝ)/4|≤1/16) : flatten z=(k:ℝ)/4 := by
  have g : |(-z)-((-k:ℤ):ℝ)/4|≤1/16 := by
    rw [Int.cast_neg,show -z- -(k:ℝ)/4= -(z-(k:ℝ)/4) by ring,abs_neg];exact h
  rw [flatten,wrapped_band k h,wrapped_band (-k) g];push_cast;ring

theorem smooth_flatten (n : ℕ) : ContDiff ℝ n flatten :=
  (((smooth_wrapped n).sub ((smooth_wrapped n).comp contDiff_neg)).div_const 2)

def collarMap (p : Seven) : Seven := Function.update p 6 (flatten (p 6))

theorem collar_glue (g : Generator) (p : Seven) : collarMap (coverMap g p)=coverMap g (collarMap p) := by
  have o (z : ℝ) : flatten (1/2-z)=1/2-flatten z := by
    have e:=flatten_period 2 (-z)
    rw [flatten_neg] at e
    convert e using 1 <;> first | congr 1;norm_num;ring | norm_num;ring
  have o' (z : ℝ) : flatten (2⁻¹-z)=2⁻¹-flatten z := by simpa using o z
  funext i;cases g <;> fin_cases i <;> simp [collarMap,coverMap,Function.update,flatten_neg,o']

theorem collar_deck (j : Fin 7→ℤ) (p : Seven) : collarMap (deck j p)=deck j (collarMap p) := by
  have plus (z : ℝ) (t : ℤ) : flatten (z+(t:ℝ))=flatten z+t := by
    simpa using (flatten_period (4*t) z)
  funext i;fin_cases i <;> simp [collarMap,deck,Function.update,plus]

theorem collar_fixed (s : Bool) (x y : ℝ) (perm : Equiv.Perm (Fin 4)) (i : Fin 5) :
    collarMap (simplexVertices s x y perm i)=simplexVertices s x y perm i := by
  have z0 : flatten 0=0 := by simpa using (flatten_band 0 (z:=0) (by norm_num))
  have z1 : flatten (1/4)=1/4 := by simpa using (flatten_band 1 (z:=1/4) (by norm_num))
  have hz : (simplexVertices s x y perm i) 6=0 ∨ (simplexVertices s x y perm i) 6=1/4 := by
    change (if decide ((perm.symm 3).val < i.val) then (1/4:ℝ) else 0)=_ ∨ _
    split <;> simp_all [simplexVertices,corner,embed,upperEnd,lowerEnd]
  have e : flatten ((simplexVertices s x y perm i) 6)=(simplexVertices s x y perm i) 6 := by
    rcases hz with h|h <;> rw [h] <;> assumption
  rw [collarMap,e,Function.update_eq_self]

end OM5.BundleRelative
