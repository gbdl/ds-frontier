module
public import OM5.BundleRelativeShift

/-! Descent of the differential translation and its two measured periods.
The shifted equations retain their given source and gravitational terms.
The input is any admissible initial cocycle in this relative model. -/
@[expose] public noncomputable section
namespace OM5.BundleRelative
open ModeInventory BundleFlux

def Twisted {n : ℕ} {R : Type*} [Neg R] (a : SC n R) : Prop :=
  (∀g s, a (glueSimplex g s)=signed (cParity g) (a s)) ∧
  ∀j s, a (deckSimplex j s)=a s

def Descends (B : DifferentialData) := Twisted B.characteristic ∧ Twisted B.potential ∧ Twisted B.curvature

theorem collared_glue {n : ℕ} (g : Generator) (s : Simplex n) :
    collared (glueSimplex g s)=coverMap g ∘ collared s :=
  funext fun i=>collar_glue g (vertices s i)
theorem collared_deck {n : ℕ} (j : Fin 7→ℤ) (s : Simplex n) :
    collared (deckSimplex j s)=deck j ∘ collared s :=
  funext fun i=>collar_deck j (vertices s i)

theorem volume_glue (g : Generator) (w : Vertices 4) :
    8*volumeOn (coverMap g ∘ w)=signed (cParity g) (8*volumeOn w) := by
  have E := volume_comparison (coverMap g ∘ w)
  have e := volume_comparison w
  change _=_+cob defectPrimitive _ at E e
  have ds (i : Fin 5) : face (coverMap g ∘ w) i=coverMap g ∘ face w i := rfl
  rw [signed_glue] at E
  simp only [cob,ds,sign_primitive] at E e
  cases h : cParity g <;> simp [h,signed,Finset.sum_neg_distrib] at E ⊢ <;> linarith only [e,E]

theorem volume_deck (j : Fin 7→ℤ) (w : Vertices 4) :
    8*volumeOn (deck j ∘ w)=8*volumeOn w := by
  have E:=volume_comparison (deck j ∘ w)
  have e:=volume_comparison w
  change _=_+cob defectPrimitive _ at E e
  have ds (i : Fin 5) : face (deck j ∘ w) i=deck j ∘ face w i := rfl
  rw [nil_deck] at E
  simp only [cob,ds,deck_primitive] at E e
  linarith only [e,E]

theorem unit_descends : Descends unitShift := by
  refine ⟨⟨fun g s=>?_,fun j s=>?_⟩,⟨fun g s=>?_,fun j s=>?_⟩,⟨fun g s=>?_,fun j s=>?_⟩⟩
  · simp [unitShift,collared_glue,signed_glue]
  · simp [unitShift,collared_deck,nil_deck]
  · simp only [unitShift,collared_glue,sign_primitive];cases cParity g <;> simp [signed]
  · simp [unitShift,collared_deck,deck_primitive]
  · simp [unitShift,collared_glue,volume_glue]
  · simp [unitShift,collared_deck,volume_deck]

theorem twisted_translate {R : Type*} [CommRing R] {n : ℕ} {a b : SC n R} (ha : Twisted a)
    (hb : Twisted b) (k : R) : Twisted (fun s=>a s+k*b s) := by
  constructor
  · intro g s
    simp only [ha.1,hb.1]
    cases cParity g <;> simp [signed] <;> ring
  · intro j s;simp [ha.2,hb.2]

theorem preserves_descent (k : ℤ) {B : DifferentialData} (h : Descends B) : Descends (translate k B) :=
  ⟨twisted_translate h.1 unit_descends.1 _,twisted_translate h.2.1 unit_descends.2.1 _,
   twisted_translate h.2.2 unit_descends.2.2 _⟩

theorem translate_zero (B : DifferentialData) : translate 0 B=B := by cases B;simp [translate]
theorem translate_inverse (k : ℤ) (B : DifferentialData) : translate (-k) (translate k B)=B := by
  rw [action_add,neg_add_cancel,translate_zero]

def pair (B : DifferentialData) : Chains 4→+ℤ := FreeAbelianGroup.lift B.characteristic

theorem collared_sweep (s : Bool) (x y : ℝ) :
    pair unitShift (sweepChain s x y)=if s then 1 else 2 := by
  have v (perm : Equiv.Perm (Fin 4)) :
      collared (affineSimplex (simplexVertices s x y perm))=simplexVertices s x y perm := by
    simp only [collared,affine_vertices]
    exact funext (collar_fixed s x y perm)
  have t:=sweep_evaluation s x y
  change liftEvaluation (sweepChain s x y)=_ at t
  simpa only [sweepChain,map_sum,map_zsmul,pair,FreeAbelianGroup.lift_apply_of,unitShift,v,
    liftEvaluation,affine_vertices] using t

theorem translated_pair (k : ℤ) (B : DifferentialData) (c : Chains 4) :
    pair (translate k B) c=pair B c+k*pair unitShift c := by
  induction c using FreeAbelianGroup.induction_on with
  | zero => simp
  | of s => simp [pair,translate]
  | neg s ih => simp_all [add_comm]
  | add a b ia ib => simp [ia,ib];ring

theorem measured_translation (k : ℤ) (B : DifferentialData) :
    pair (translate k B) (sweepChain false 0 0)-pair B (sweepChain false 0 0)=2*k ∧
    pair (translate k B) (sweepChain true (1/4) (1/4))-pair B (sweepChain true (1/4) (1/4))=k := by
  rw [translated_pair,translated_pair,collared_sweep,collared_sweep];constructor <;> simp <;> ring

/-- The degree-four relative differential translation for any fixed background.
Both its measured jumps, the signed descent, the shifted cochain equations and
the unchanged restrictions on the entire designated collars are theorems. -/
theorem relative_flux_action (k : ℤ) (B : DifferentialData) {o shift source}
    (hd : Descends B) (hb : HasDefects B o shift source) :
    Descends (translate k B) ∧ HasDefects (translate k B) o shift source ∧
    translate (-k) (translate k B)=B ∧
    (∀s : Simplex 4,inBand s → (translate k B).characteristic s=B.characteristic s ∧
       (translate k B).curvature s=B.curvature s) ∧
    (∀s : Simplex 3,inBand s → (translate k B).potential s=B.potential s) ∧
    pair (translate k B) (sweepChain false 0 0)-pair B (sweepChain false 0 0)=2*k ∧
    pair (translate k B) (sweepChain true (1/4) (1/4))-pair B (sweepChain true (1/4) (1/4))=k :=
  ⟨preserves_descent k hd,preserves_shift hb k,translate_inverse k B,(unchanged_on_collars k B).1,
    (unchanged_on_collars k B).2,(measured_translation k B).1,(measured_translation k B).2⟩

end OM5.BundleRelative
