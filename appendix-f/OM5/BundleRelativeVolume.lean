module
public import OM5.BundleRelativeCochain

/-! Real oriented affine volume as a cochain. The explicit comparison
between the coordinate cup and alternating affine simplex volume is
translation invariant, parity-equivariant and zero when z is constant. -/
@[expose] public noncomputable section
namespace OM5.BundleRelative
open ModeInventory BundleFlux

def delta (p q : Seven) : Four := fun i=>realEdge i p q

theorem delta_add (p q r : Seven) : delta p r=delta p q+delta q r := by
  funext i;simp [delta,realEdge]

/-- A polynomial on the three edge increments. Its coefficients clear
the 4! denominator in affine simplex volume. -/
def shuffle (a b c : Four) : ℝ :=
    0
    - 9 * a 0 * a 1 * b 2 * c 3
    + 3 * a 0 * a 1 * c 2 * b 3
    + 1 * a 0 * b 1 * a 2 * c 3
    + 8 * a 0 * b 1 * b 2 * c 3
    - 1 * a 0 * b 1 * c 2 * a 3
    - 2 * a 0 * b 1 * c 2 * b 3
    - 6 * a 0 * b 1 * c 2 * c 3
    - 3 * a 0 * c 1 * a 2 * b 3
    + 1 * a 0 * c 1 * b 2 * a 3
    + 2 * a 0 * c 1 * b 2 * b 3
    + 6 * a 0 * c 1 * b 2 * c 3
    - 1 * b 0 * a 1 * a 2 * c 3
    - 8 * b 0 * a 1 * b 2 * c 3
    + 1 * b 0 * a 1 * c 2 * a 3
    + 2 * b 0 * a 1 * c 2 * b 3
    - 1 * b 0 * c 1 * a 2 * a 3
    - 2 * b 0 * c 1 * a 2 * b 3
    + 3 * c 0 * a 1 * a 2 * b 3
    - 1 * c 0 * a 1 * b 2 * a 3
    - 2 * c 0 * a 1 * b 2 * b 3
    - 6 * c 0 * a 1 * b 2 * c 3
    + 1 * c 0 * b 1 * a 2 * a 3
    + 2 * c 0 * b 1 * a 2 * b 3

theorem shuffle_cob (a b c d : Four) :
    shuffle b c d - shuffle (a+b) c d + shuffle a (b+c) d -
    shuffle a b (c+d) + shuffle a b c =
    24*(a 0*b 1*c 2*d 3) - jac ![a,b,c,d] := by
  rw [jac,Matrix.det_succ_row_zero]
  simp [shuffle,Fin.sum_univ_succ,Matrix.det_fin_three,Matrix.submatrix,Fin.succAbove,
    Fin.succ,Matrix.of_apply]
  ring

def volumeOn (w : Vertices 4) : ℝ := jac ![delta (w 0) (w 1),delta (w 1) (w 2),
  delta (w 2) (w 3),delta (w 3) (w 4)]/24

def volumeCorrection (w : Vertices 3) : ℝ := shuffle (delta (w 0) (w 1)) (delta (w 1) (w 2))
  (delta (w 2) (w 3))/24

theorem volume_cob (w : Vertices 4) :
    realCup w = volumeOn w + cob volumeCorrection w := by
  have h:=shuffle_cob (delta (w 0) (w 1)) (delta (w 1) (w 2)) (delta (w 2) (w 3)) (delta (w 3) (w 4))
  rw [←delta_add,←delta_add,←delta_add] at h
  simp [cob,face,volumeCorrection,volumeOn,realCup,Fin.sum_univ_succ,Fin.succAbove,Fin.succ,Function.comp]
  unfold delta at h ⊢
  linear_combination -h/24

theorem volume_comparison (w : Vertices 4) :
    (integerClass w:ℝ)=8*volumeOn w + cob (fun v=> primitive v + 8*volumeCorrection v) w := by
  have h:=real_comparison w
  rw [volume_cob] at h
  unfold cob at *
  simp only [mul_add,Finset.sum_add_distrib,mul_left_comm _ (8:ℝ),←Finset.mul_sum]
  linarith only [h]

theorem shuffle_action (g : Generator) (a b c : Four) :
    shuffle (fun i=>signed (flipAxis g i) (a i)) (fun i=>signed (flipAxis g i) (b i))
      (fun i=>signed (flipAxis g i) (c i))=signed (cParity g) (shuffle a b c) := by
  cases g <;> simp [shuffle,flipAxis,transverseAxes,flipSlot,signed,cParity] <;> ring

theorem shuffle_deck (j : Fin 7→ℤ) (w : Vertices 3) : volumeCorrection (deck j ∘ w)=volumeCorrection w := by
  have d (p q : Seven) : delta (deck j p) (deck j q)=delta p q := funext (fun i=>realEdge_deck j i p q)
  simp [volumeCorrection,d]

theorem shuffle_glue (g : Generator) (w : Vertices 3) :
    volumeCorrection (coverMap g ∘ w)=signed (cParity g) (volumeCorrection w) := by
  have d (p q : Seven) : delta (coverMap g p) (coverMap g q)=fun i=>signed (flipAxis g i) (delta p q i) :=
    funext (fun i=>realEdge_action g i p q)
  simp only [volumeCorrection,Function.comp_apply,d,shuffle_action]
  cases cParity g <;> simp [signed,neg_div]

theorem shuffle_relative (w : Vertices 3) (h : ∀i,w i 6=w 0 6) : volumeCorrection w=0 := by
  have z (i j : Fin 4) : delta (w i) (w j) 3=0 := by
    change w j 6-w i 6=0
    rw [h j,h i,sub_self]
  simp [volumeCorrection,shuffle,z]

end OM5.BundleRelative
