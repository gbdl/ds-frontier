module
public import OM5.BundleRelativeCochain

/-! The integral representative vanishes throughout open collars of every
quarter-period z plane. Its real comparison primitive restricts to zero
on the planes themselves. -/
@[expose] public noncomputable section
namespace OM5.BundleRelative
open ModeInventory BundleFlux

def oddZ (l : Label) : ℤ :=
  (if l.2.2 then -1 else 1)*(if l.2.1 then 3 else 1)

theorem cuts_z (l : Label) : cuts l 3=(oddZ l:ℝ)/8 := by
  rcases l with ⟨a,b,c⟩; cases b <;> cases c <;> norm_num [cuts,oddZ]

theorem z_odd (l : Label) : oddZ l%2=1 := by
  rcases l with ⟨a,b,c⟩; cases b <;> cases c <;> norm_num [oddZ]

def slitHeight (k : ℤ) (l : Label) : ℤ := (2*k-oddZ l)/8
def nearPlane (k : ℤ) (p : Seven) : Prop := |p 6-(k:ℝ)/4|≤1/16

theorem lift_open (b : Bool) (v : ℝ) (h : ℤ) (lo : (h:ℝ)<v) (hi : v<h+1) : liftAt b v=h := by
  cases b
  · exact Int.floor_eq_iff.mpr ⟨lo.le,hi⟩
  · have e : ⌊-v⌋= -h-1 := Int.floor_eq_iff.mpr (by push_cast; constructor <;> linarith)
    simp [liftAt,e]

theorem height_band (k : ℤ) (l : Label) (p : Seven) (hz : nearPlane k p) :
    height l 3 p=slitHeight k l := by
  have od:=z_odd l
  have h₁ : 8*slitHeight k l+1 ≤2*k-oddZ l := by unfold slitHeight;omega
  have h₂ : 2*k-oddZ l≤8*slitHeight k l+7 := by unfold slitHeight;omega
  have a : 8*(slitHeight k l:ℝ)+1≤2*(k:ℝ)-(oddZ l:ℝ) := by exact_mod_cast h₁
  have b : 2*(k:ℝ)-(oddZ l:ℝ)≤8*(slitHeight k l:ℝ)+7 := by exact_mod_cast h₂
  obtain ⟨lo,hi⟩:=abs_le.mp hz
  apply lift_open
  all_goals rw [displacement,cuts_z,show transverseAxes 3=6 from rfl]
  all_goals linarith

theorem supported_away (k : ℤ) (w : Vertices 4) (h : ∀i,nearPlane k (w i)) :
    integerClass w=0 := by
  apply Finset.sum_eq_zero
  intro l _
  have z : edge l 3 (w 3) (w 4)=0 := by rw [edge,height_band k l _ (h 4),height_band k l _ (h 3),sub_self]
  simp [product,z]

theorem heightSum (k : ℤ) : (∑ l : Label,slitHeight k l)=2*k-4 := by
  have term (s b c : Bool) : slitHeight k (s,b,c)=
      (2*k-(if c then -1 else 1)*(if b then 3 else 1))/8 := rfl
  simp [Fintype.sum_prod_type,Fintype.sum_bool,term]
  omega

theorem zero_error_sum (k : ℤ) (p : Seven) (h : p 6=(k:ℝ)/4) :
    (∑l : Label,errorAt l 3 p)=0 := by
  have near : nearPlane k p := by simp [nearPlane,h]
  have ce : (∑l : Label,cuts l 3)=0 := by norm_num [Fintype.sum_prod_type,Fintype.sum_bool,cuts]
  simp only [errorAt,height_band k _ _ near,displacement,show transverseAxes 3=6 from rfl,h]
  simp only [sub_sub,Finset.sum_add_distrib,Finset.sum_sub_distrib,←Int.cast_sum,heightSum,ce]
  norm_num [Fintype.card_prod]
  ring

theorem relative_primitive (k : ℤ) (w : Vertices 3) (h : ∀i,w i 6=(k:ℝ)/4) :
    primitive w=0 := by
  have near (i) : nearPlane k (w i) := by simp [nearPlane,h]
  have ez (l) : edge l 3 (w 2) (w 3)=0 := by simp [edge,height_band k l _ (near _)]
  simp only [primitive,correction,ez,Int.cast_zero,mul_zero,sub_self,add_zero,zero_sub,
    Finset.sum_neg_distrib,←Finset.mul_sum,zero_error_sum k _ (h 3),mul_zero,neg_zero]

end OM5.BundleRelative
