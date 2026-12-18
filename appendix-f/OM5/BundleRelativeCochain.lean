module
public import OM5.BundleRelativeCuts
public import OM5.BundleFluxCollapse

/-! An integral Alexander--Whitney cocycle on the entire seven-dimensional
cover and its equivariant real coboundary comparison with the coefficient-eight
product of the four normal coordinate classes. The formulas use only the
ordered vertices of a simplex, allowing arbitrary continuous lifted simplices. -/
@[expose] public noncomputable section
namespace OM5.BundleRelative
open ModeInventory BundleFlux

abbrev Vertices (n : ℕ) := Fin (n+1) → Seven
def product (l : Label) (w : Vertices 4) : ℤ :=
  edge l 0 (w 0) (w 1)*edge l 1 (w 1) (w 2)*edge l 2 (w 2) (w 3)*edge l 3 (w 3) (w 4)
def integerClass (w : Vertices 4) : ℤ := ∑l, product l w
def face {n : ℕ} (w : Vertices (n+1)) (i : Fin (n+2)) : Vertices n := w ∘ i.succAbove
def cob {A : Type*} [Ring A] {n : ℕ} (c : Vertices n→A) (w : Vertices (n+1)) : A :=
  ∑i : Fin (n+2), (-1:A)^i.val*c (face w i)

theorem closed_single (l : Label) (w : Vertices 5) : cob (product l) w=0 := by
  simp [cob,face,product,edge,Fin.sum_univ_succ,Fin.succAbove,Fin.succ,Function.comp]
  ring

theorem closed (w : Vertices 5) : cob integerClass w=0 := by
  unfold cob integerClass
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm]
  exact Finset.sum_eq_zero (fun l _=>closed_single l w)

theorem product_glue (g : Generator) (l : Label) (w : Vertices 4) :
    product (changeLabel g l) (coverMap g ∘ w)=signed (cParity g) (product l w) := by
  simp only [product,Function.comp_apply,edge_glue]
  cases g <;> simp [flipAxis,transverseAxes,flipSlot,signed,cParity]

theorem signed_glue (g : Generator) (w : Vertices 4) :
    integerClass (coverMap g ∘ w)=signed (cParity g) (integerClass w) := by
  unfold integerClass
  rw [← Equiv.sum_comp (labelPerm g) (fun l=>product l (coverMap g ∘ w))]
  change (∑l,product (changeLabel g l) (coverMap g ∘ w))=_
  simp_rw [product_glue]
  cases cParity g <;> simp [signed]

theorem nil_deck (j : Fin 7→ℤ) (w : Vertices 4) : integerClass (deck j ∘ w)=integerClass w := by
  simp [integerClass,product,edge_deck]

def realEdge (i : Fin 4) (p q : Seven) := q (transverseAxes i)-p (transverseAxes i)
def realCup (w : Vertices 4) : ℝ :=
  realEdge 0 (w 0) (w 1)*realEdge 1 (w 1) (w 2)*realEdge 2 (w 2) (w 3)*realEdge 3 (w 3) (w 4)

def errorAt (l : Label) (i : Fin 4) (p : Seven) : ℝ :=
  (height l i p:ℝ)+1/2-displacement l i p

theorem error_action (g : Generator) (l : Label) (i : Fin 4) (p : Seven) :
    errorAt (changeLabel g l) i (coverMap g p)=signed (flipAxis g i) (errorAt l i p) := by
  obtain ⟨k,h⟩:=displacement_action g l i
  simp only [errorAt,height,tie_action,h,lift_translate,lift_reflect,Int.cast_add,Int.cast_sub]
  cases flipAxis g i <;> simp [signed] <;> ring

theorem error_deck (j : Fin 7→ℤ) (l : Label) (i : Fin 4) (p : Seven) :
    errorAt l i (deck j p)=errorAt l i p := by
  have d : displacement l i (deck j p)=displacement l i p+j (transverseAxes i) := by
    fin_cases i <;> simp [displacement,deck,transverseAxes] <;> ring
  simp only [errorAt,height,tie_deck,d,lift_translate,Int.cast_add]
  ring

theorem realEdge_action (g : Generator) (i : Fin 4) (p q : Seven) :
    realEdge i (coverMap g p) (coverMap g q)=signed (flipAxis g i) (realEdge i p q) := by
  cases g <;> fin_cases i <;> simp [realEdge,transverseAxes,coverMap,signed,flipAxis,flipSlot] <;> ring

theorem realEdge_deck (j : Fin 7→ℤ) (i : Fin 4) (p q : Seven) :
    realEdge i (deck j p) (deck j q)=realEdge i p q := by
  fin_cases i <;> simp [realEdge,deck,transverseAxes] <;> ring

/-- A real primitive for the difference, written with right-hand factors
still integral. The half in errorAt makes the primitive strictly twisted
equivariant even for vertices lying on a cut. -/
def correction (l : Label) (w : Vertices 3) : ℝ :=
  errorAt l 0 (w 0)*edge l 1 (w 0) (w 1)*edge l 2 (w 1) (w 2)*edge l 3 (w 2) (w 3) -
  realEdge 0 (w 0) (w 1)*errorAt l 1 (w 1)*edge l 2 (w 1) (w 2)*edge l 3 (w 2) (w 3) +
  realEdge 0 (w 0) (w 1)*realEdge 1 (w 1) (w 2)*errorAt l 2 (w 2)*edge l 3 (w 2) (w 3) -
  realEdge 0 (w 0) (w 1)*realEdge 1 (w 1) (w 2)*realEdge 2 (w 2) (w 3)*errorAt l 3 (w 3)

def primitive (w : Vertices 3) := ∑l,correction l w

theorem correction_glue (g : Generator) (l : Label) (w : Vertices 3) :
    correction (changeLabel g l) (coverMap g ∘ w)=signed (cParity g) (correction l w) := by
  simp only [correction,Function.comp_apply,error_action,edge_glue,realEdge_action]
  cases g <;> simp [flipAxis,transverseAxes,flipSlot,signed,cParity] <;> ring

theorem primitive_glue (g : Generator) (w : Vertices 3) :
    primitive (coverMap g ∘ w)=signed (cParity g) (primitive w) := by
  unfold primitive
  rw [← Equiv.sum_comp (labelPerm g) (fun l=>correction l (coverMap g ∘ w))]
  change (∑l,correction (changeLabel g l) (coverMap g ∘ w))=_
  simp_rw [correction_glue]
  cases cParity g <;> simp [signed]

theorem primitive_deck (j : Fin 7→ℤ) (w : Vertices 3) : primitive (deck j ∘ w)=primitive w := by
  simp [primitive,correction,realEdge_deck,error_deck,edge_deck]

theorem correction_cob (l : Label) (w : Vertices 4) :
    cob (correction l) w=(product l w:ℝ)-realCup w := by
  simp [cob,face,correction,product,realCup,edge,errorAt,displacement,realEdge,
    Fin.sum_univ_succ,Fin.succAbove,Fin.succ,Function.comp]
  ring

theorem real_comparison (w : Vertices 4) : (integerClass w:ℝ)=8*realCup w+cob primitive w := by
  have h : cob primitive w=∑l,cob (correction l) w := by
    unfold cob primitive
    simp only [Finset.mul_sum]
    rw [Finset.sum_comm]
  rw [h]
  simp_rw [correction_cob]
  simp [integerClass,Finset.sum_sub_distrib,Fintype.card_prod]

end OM5.BundleRelative
