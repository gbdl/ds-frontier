module
public import OM5.BundleRelativeBands
public import Mathlib.Geometry.Convex.ConvexSpace.Topology
public import Mathlib.Algebra.FreeAbelianGroup.Finsupp

/-! A signed relative quotient of the singular chains of the seven-dimensional
cover. One divides by the Nil deck and generator relations, singular boundaries,
and simplices in the designated collars. Integer evaluation factors through
this quotient. -/
@[expose] public noncomputable section
namespace OM5.BundleRelative
open ModeInventory BundleFlux Convexity

abbrev Domain (n : ℕ) := StdSimplex ℝ (Fin (n+1))
abbrev Simplex (n : ℕ) := C(Domain n,Seven)
abbrev Chains (n : ℕ) := FreeAbelianGroup (Simplex n)
abbrev cell {n : ℕ} (s : Simplex n) : Chains n := FreeAbelianGroup.of s

def vertices {n : ℕ} (s : Simplex n) : Vertices n := fun i=>s (.single i)
def boundaryFace {n : ℕ} (s : Simplex (n+1)) (i : Fin (n+2)) : Simplex n :=
  s.comp ⟨StdSimplex.map i.succAbove,StdSimplex.continuous_map ℝ i.succAbove⟩

theorem face_vertices {n : ℕ} (s : Simplex (n+1)) (i : Fin (n+2)) :
    vertices (boundaryFace s i)=face (vertices s) i := by
  funext j
  simp [boundaryFace,vertices,face]

def bdry {n : ℕ} : Chains (n+1)→+Chains n := FreeAbelianGroup.lift fun s=>
  ∑i : Fin (n+2), ((-1:ℤ)^i.val) • cell (boundaryFace s i)

def liftEvaluation : Chains 4→+ℤ := FreeAbelianGroup.lift fun s=>integerClass (vertices s)

theorem evaluation_boundary (s : Simplex 5) : liftEvaluation (bdry (cell s))=0 := by
  simpa [bdry,liftEvaluation,face_vertices,zsmul_eq_mul,cob] using closed (vertices s)

def glueSimplex {n : ℕ} (g : Generator) (s : Simplex n) : Simplex n :=
  (⟨coverMap g, by cases g <;> unfold coverMap <;> fun_prop⟩ : C(Seven,Seven)).comp s
def deckSimplex {n : ℕ} (j : Fin 7→ℤ) (s : Simplex n) : Simplex n :=
  (⟨deck j, by apply continuous_pi;intro i;by_cases h : i=4 <;> simp [deck,h] <;> fun_prop⟩ :
     C(Seven,Seven)).comp s

def inBand {n : ℕ} (s : Simplex n) : Prop := ∃ k : ℤ, ∀t,nearPlane k (s t)

inductive Relation : Chains 4→Prop where
  | glide (g : Generator) (s : Simplex 4) :
      Relation (cell (glueSimplex g s)-signed (cParity g) (cell s))
  | lattice (j : Fin 7→ℤ) (s : Simplex 4) : Relation (cell (deckSimplex j s)-cell s)
  | relative (s : Simplex 4) (h : inBand s) : Relation (cell s)
  | boundary (s : Simplex 5) : Relation (bdry (cell s))

def relations := AddSubgroup.closure {z | Relation z}
abbrev RelPeriodChains := Chains 4 ⧸ relations

theorem relations_zero : relations≤liftEvaluation.ker := by
  apply (AddSubgroup.closure_le _).mpr
  intro z e
  change liftEvaluation z=0
  cases e with
  | glide g s =>
    have h:=signed_glue g (vertices s)
    change integerClass (vertices (glueSimplex g s))=_ at h
    cases hg : cParity g <;> simp_all [signed,liftEvaluation]
  | lattice j s =>
    simp only [map_sub,liftEvaluation,FreeAbelianGroup.lift_apply_of]
    exact sub_eq_zero.mpr (nil_deck j (vertices s))
  | relative s h =>
    obtain ⟨k,h⟩:=h
    simp only [liftEvaluation,FreeAbelianGroup.lift_apply_of]
    exact supported_away k (vertices s) (fun i=>h (.single i))
  | boundary s => exact evaluation_boundary s

/-- Evaluation on the relative, twisted coinvariants modulo all singular
five-boundaries. This is defined on (classes of) four-chains, hence on
every relative cycle they contain. -/
def integralPeriod : RelPeriodChains→+ℤ := QuotientAddGroup.lift relations liftEvaluation relations_zero

theorem on_simplex (s : Simplex 4) : integralPeriod (QuotientAddGroup.mk (cell s))=integerClass (vertices s) := by
  simp [integralPeriod,liftEvaluation]

end OM5.BundleRelative
