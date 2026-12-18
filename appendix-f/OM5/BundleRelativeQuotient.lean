module
public import OM5.BundleRelativeCurvature
public import Mathlib.Topology.Homotopy.Lifting
public import Mathlib.Analysis.Convex.Contractible
public import Mathlib.Analysis.Convex.StdSimplex
public import Mathlib.Topology.Algebra.Module.LocallyConvex

/-! Ordinary singular simplices on the evenly covered locus of the quotient
by the physical affine transformations. Changing a lift changes a twisted
coefficient by the same deck word that carries the initial vertex. -/
@[expose] public noncomputable section
namespace OM5.BundleRelative
open ModeInventory BundleFlux Convexity Topology

def undo : Generator→Seven→Seven
  | .a,p=> ![-p 0,p 1-1/2,-p 2,p 3,1-p 4,1/2-p 5,p 6]
  | .b,p=> ![p 0-1/2,-p 1,p 2,-p 3,-p 4-2*p 1,-p 5,p 6]
  | .p,p=> ![p 0,p 1,p 2,p 3,p 4,p 5,-p 6]
  | .omega,p=> ![p 0,p 1,p 2-1/2,p 3-1/2,p 4-1/2,p 5-1/2,1/2-p 6]

def affineGlide (g : Generator) : Seven ≃ₜ Seven where
  toFun := coverMap g
  invFun := undo g
  left_inv p := by funext i;cases g <;> fin_cases i <;> simp [undo,coverMap] <;> ring
  right_inv p := by funext i;cases g <;> fin_cases i <;> simp [undo,coverMap] <;> ring
  continuous_toFun := by cases g <;> unfold coverMap <;> fun_prop
  continuous_invFun := by cases g <;> unfold undo <;> fun_prop

def deckUndo (j : Fin 7→ℤ) (p : Seven) : Seven := fun i=>
  p i-j i+if i=4 then 4*j 0*(p 1-j 1) else 0

def affineDeck (j : Fin 7→ℤ) : Seven ≃ₜ Seven where
  toFun := deck j
  invFun := deckUndo j
  left_inv p := by funext i;by_cases h : i=4 <;> simp [deckUndo,deck,h] <;> ring
  right_inv p := by funext i;by_cases h : i=4 <;> simp [deckUndo,deck,h] <;> ring
  continuous_toFun := by apply continuous_pi;intro i;by_cases h : i=4 <;> simp [deck,h] <;> fun_prop
  continuous_invFun := by apply continuous_pi;intro i;by_cases h : i=4 <;> simp [deckUndo,h] <;> fun_prop

inductive Word
  | one
  | glide (g : Generator)
  | nil (j : Fin 7→ℤ)
  | inv (w : Word)
  | thenDo (w v : Word)

def wordMap : Word→Seven ≃ₜ Seven
  | .one=>Homeomorph.refl _
  | .glide g=>affineGlide g
  | .nil j=>affineDeck j
  | .inv w=>(wordMap w).symm
  | .thenDo w v=>(wordMap w).trans (wordMap v)

def parity : Word→Bool
  | .one | .nil _=>false
  | .glide g=>cParity g
  | .inv w=>parity w
  | .thenDo w v=>xor (parity w) (parity v)

def orbitSpace : Setoid Seven where
  r p q := ∃w,wordMap w p=q
  iseqv := ⟨fun _=>⟨.one,rfl⟩,fun ⟨w,h⟩=>⟨.inv w,(wordMap w).symm_apply_eq.mpr h.symm⟩,
    fun ⟨w,h⟩ ⟨v,h'⟩=>⟨.thenDo w v,by change wordMap v (wordMap w _)=_;rw [h,h']⟩⟩
abbrev Space := Quotient orbitSpace
def projection (p : Seven) : Space := Quotient.mk orbitSpace p
theorem same_projection (w : Word) (p : Seven) : projection (wordMap w p)=projection p :=
  (Quotient.sound (s:=orbitSpace) ⟨w,rfl⟩).symm

def actSimplex {n : ℕ} (w : Word) (s : Simplex n) : Simplex n := (⟨wordMap w,(wordMap w).continuous⟩ : C(Seven,Seven)).comp s

theorem word_twist {n : ℕ} {R : Type*} [AddCommGroup R] {a : SC n R} (ha : Twisted a) (w : Word)
    (s : Simplex n) : a (actSimplex w s)=signed (parity w) (a s) := by
  induction w generalizing s with
  | one => rfl
  | glide g => exact ha.1 g s
  | nil j => exact ha.2 j s
  | inv w ih =>
    have e : actSimplex w (actSimplex (.inv w) s)=s := by apply ContinuousMap.ext;intro t;exact (wordMap w).apply_symm_apply (s t)
    have h:=ih (actSimplex (.inv w) s)
    rw [e] at h
    change _=signed (parity w) (a s)
    cases he : parity w <;> simp_all [signed]
  | thenDo w v iw iv =>
    change a (actSimplex v (actSimplex w s))=signed (xor (parity w) (parity v)) _
    rw [iv,iw]
    cases parity w <;> cases parity v <;> simp [signed]

/-- The coefficient over a projected point is recorded by a lift of that
point and a number; changing both by the same signed word makes the same
coefficient. -/
def coeffOrbit (R : Type*) [AddCommGroup R] : Setoid (Seven×R) where
  r a b := ∃w,wordMap w a.1=b.1 ∧ signed (parity w) a.2=b.2
  iseqv := by
    refine ⟨fun a=>⟨.one,rfl,rfl⟩,?_,?_⟩
    · rintro a b ⟨w,h,e⟩;refine ⟨.inv w,(wordMap w).symm_apply_eq.mpr h.symm,?_⟩
      change signed (parity w) b.2=a.2
      rw [←e];cases parity w <;> simp [signed]
    · rintro a b c ⟨w,h,e⟩ ⟨v,h',e'⟩;refine ⟨.thenDo w v,?_,?_⟩
      · change wordMap v (wordMap w _)=_;rw [h,h']
      · change signed (xor (parity w) (parity v)) a.2=c.2
        rw [←e',←e];cases parity w <;> cases parity v <;> simp [signed]

def valueAtLift {n : ℕ} {R : Type*} [AddCommGroup R] (a : SC n R) (s : Simplex n) :
    Quotient (coeffOrbit R) := Quotient.mk _ (s (.single 0),a s)

def regular : Set Space := {b|IsEvenlyCovered projection b (projection ⁻¹' {b})}
theorem regularCover : IsCoveringMapOn projection regular := fun _ h=>h

private def geomSimplex (n : ℕ) : Domain n ≃ₜ stdSimplex ℝ (Fin (n+1)) :=
  (StdSimplex.isEmbedding_toFun_comp_weights ℝ _).toHomeomorph.trans (.setCongr (by
    rw [StdSimplex.range_toFun_comp_weights];ext v;simp [stdSimplex]))

private instance simplex_contractible (n : ℕ) : ContractibleSpace (Domain n) := by
  rw [(geomSimplex n).contractibleSpace_iff]
  exact (convex_stdSimplex ℝ _).contractibleSpace ⟨_,single_mem_stdSimplex ℝ 0⟩
private instance simplex_locally_path_connected (n : ℕ) : LocallyPathConnectedSpace (Domain n) := by
  letI := (convex_stdSimplex ℝ (Fin (n+1))).locallyPathConnectedSpace
  exact (geomSimplex n).symm.locallyPathConnectedSpace

/-- Every ordinary singular simplex in the evenly covered part lifts,
and its lift is unique once the first vertex is specified. -/
theorem based_lift {n : ℕ} (s : C(Domain n,Space)) (h : ∀t,s t∈regular) (p : Seven)
    (hp : projection p=s (.single 0)) :
    ∃! t : Simplex n,t (.single 0)=p ∧ projection ∘ t=s :=
  regularCover.existsUnique_continuousMap_lifts s hp h

theorem lift_word {n : ℕ} (s : C(Domain n,Space)) (h : ∀t,s t∈regular) (a b : Simplex n)
    (ha : projection ∘ a=s) (hb : projection ∘ b=s) : ∃w,actSimplex w a=b := by
  let v : Domain n := .single 0
  have hp : projection (a v)=projection (b v) := (congrFun ha v).trans (congrFun hb v).symm
  obtain ⟨w,hw⟩ := Quotient.exact (s:=orbitSpace) hp
  refine ⟨w,?_⟩
  apply (based_lift s h (b v) (congrFun hb v)).unique
  · refine ⟨hw,?_⟩
    funext t;exact (same_projection w (a t)).trans (congrFun ha t)
  · exact ⟨rfl,hb⟩

/-- The value in the signed coefficient fibre on the base simplex is
well-defined; this applies to the translated integral and real cochains.
The conclusion asserts existence as well as independence of all lifts. -/
theorem descended_evaluation {n : ℕ} {R : Type*} [AddCommGroup R] {a : SC n R} (ht : Twisted a)
    (s : C(Domain n,Space)) (h : ∀t,s t∈regular) :
    ∃! value : Quotient (coeffOrbit R), ∀t : Simplex n, projection ∘ t=s → valueAtLift a t=value := by
  obtain ⟨p,hp⟩:=Quotient.exists_rep (s (.single 0))
  obtain ⟨t,ht',_⟩:=based_lift s h p hp
  refine ⟨valueAtLift a t,?_,?_⟩
  · intro b hb
    obtain ⟨w,rfl⟩:=lift_word s h b t hb ht'.2
    exact Quotient.sound (s:=coeffOrbit R) ⟨w,rfl,(word_twist ht w b).symm⟩
  · intro v hv;exact (hv _ ht'.2).symm

end OM5.BundleRelative
