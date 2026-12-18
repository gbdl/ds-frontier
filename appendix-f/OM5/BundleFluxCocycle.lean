module
public import OM5.BundleFluxThom

/-! The integral cochain counting the eight normal tubes on the periodic
normal grid. Its pullback evaluates to zero on boundaries of oriented
coordinate five-cubes; the twist cancels the normal orientation change.
The coefficients on the central cells count intersections with sign. -/
@[expose] public noncomputable section
namespace OM5.BundleFlux
open ModeInventory

def transverseAxes : Fin 4→Fin 7 := ![2,3,5,6]

def thomCoefficient (q : Eighths) : ℤ := ∑ l : Label,if mark l=q then 1 else 0

theorem coefficient_mark (l : Label) : thomCoefficient (mark l)=1 := by
  classical simp [thomCoefficient,mark_injective.eq_iff]

theorem coefficient_outside (q : Eighths) (h : q∉Set.range mark) : thomCoefficient q=0 := by
  exact Finset.sum_eq_zero (fun l _=>if_neg (fun e=>h ⟨l,e⟩))

theorem coefficient_invariant (g : Generator) (q : Eighths) :
    thomCoefficient (normalAction g q)=thomCoefficient q := by
  have invol (w : Eighths) : normalAction g (normalAction g w)=w := by
    cases g <;> funext i <;> fin_cases i <;> simp [normalAction] <;> ring <;> simp [show (8:ZMod 8)=0 by decide]
  by_cases hm : q∈Set.range mark
  · obtain ⟨l,rfl⟩:=hm
    rw [mark_action,coefficient_mark,coefficient_mark]
  · rw [coefficient_outside q hm,coefficient_outside]
    rintro ⟨l,hl⟩
    exact hm ⟨changeLabel g l,(mark_action g l).symm.trans ((congrArg (normalAction g) hl).trans (invol q))⟩

/-- A parameter axis moves the normal point only if it is u,v,s, or z. -/
def advance (q : Eighths) (axis : Fin 7) : Eighths := fun j=>
  if transverseAxes j=axis then q j+1 else q j

def active (directions : Fin 4→Fin 7) : Prop :=
  ∀ j : Fin 4, ∃ i, directions i=transverseAxes j

/-- Orientation of each ordered four-frame is read from the determinant
of the normal projection. -/
def normalDegree (directions : Fin 4→Fin 7) : ℤ :=
  (Matrix.of fun i j : Fin 4 => if transverseAxes i=directions j then (1:ℤ) else 0).det

def cellValue (q : Eighths) (directions : Fin 4→Fin 7) : ℤ := normalDegree directions*thomCoefficient q

theorem missing_direction (d : Fin 4→Fin 7) (h : ¬active d) : normalDegree d=0 := by
  unfold active at h
  push Not at h
  obtain ⟨i,hi⟩:=h
  apply Matrix.det_eq_zero_of_row_eq_zero i
  intro j
  simp [Ne.symm (hi j)]

/-- Opposite faces in a five-cell either both miss a normal direction,
or they share the same normal label. Thus each face-pair contribution
to the integral cubical coboundary is zero. -/
theorem opposite_faces (q : Eighths) (d : Fin 5→Fin 7) (hd : Function.Injective d) (k : Fin 5) :
    cellValue (advance q (d k)) (d ∘ k.succAbove)-cellValue q (d ∘ k.succAbove)=0 := by
  by_cases h : active (d ∘ k.succAbove)
  · have en : advance q (d k)=q := by
      funext i
      apply if_neg
      intro e
      obtain ⟨j,hj⟩:= h i
      exact k.succAbove_ne j (hd (hj.trans e))
    rw [en,sub_self]
  · simp [cellValue,missing_direction _ h]

theorem integral_cocycle (q : Eighths) (d : Fin 5→Fin 7) (hd : Function.Injective d) :
    (∑ k : Fin 5,(-1:ℤ)^k.val*(cellValue (advance q (d k)) (d ∘ k.succAbove)-
      cellValue q (d ∘ k.succAbove)))=0 := by simp [opposite_faces q d hd]

theorem normal_degree_unit : normalDegree transverseAxes=1 := by
  have h : Function.Injective transverseAxes := by decide +revert
  have e : (Matrix.of fun i j : Fin 4=>if transverseAxes i=transverseAxes j then (1:ℤ) else 0)=1 := by
    ext i j;simp [Matrix.one_apply,h.eq_iff]
  rw [normalDegree,e,Matrix.det_one]

/-- Intersection pairing with a cellular chain with signed multiplicities. -/
def evaluateCells (C : Eighths→ℤ) := ∑q,C q * cellValue q transverseAxes

theorem evaluate_labels (C : Eighths→ℤ) : evaluateCells C=∑l,C (mark l) := by
  classical
  simp only [evaluateCells,cellValue,normal_degree_unit,one_mul,thomCoefficient,Finset.mul_sum]
  rw [Finset.sum_comm]
  congr 1;funext l; simp [mul_ite]

def lowerCells (q : Eighths) : ℤ := if (q 3).val<2 then 1 else 0
def smallCells (q : Eighths) : ℤ := if (q 3).val<2 ∧ (q 2).val<4 then 1 else 0

theorem integral_step : evaluateCells (fun _=>1)=8 ∧ evaluateCells lowerCells=2 ∧ evaluateCells smallCells=1 := by
  rw [evaluate_labels,evaluate_labels,evaluate_labels]
  decide

/-- No cell bearing witness charge meets a wall or the central source plane.
Here the selected central z labels are in eighths and the normal-cell
half-width is 1/16. -/
theorem relative_support (q : Eighths) (h : (q 3).val%2=0) : thomCoefficient q=0 := by
  apply coefficient_outside
  rintro ⟨l,rfl⟩
  have diff : ∀ l : Label,(mark l 3).val%2≠0 := by decide
  exact diff l h

theorem measured_shift (c p : ℝ) (other : Components) (Y : TransverseField) :
    genericIntegral (density c (p+8) other Y 0 0)-genericIntegral (density c p other Y 0 0)=
      (evaluateCells lowerCells : ℝ) ∧
    smallIntegral (density c (p+8) other Y (1/4) (1/4))-smallIntegral (density c p other Y (1/4) (1/4))=
      (evaluateCells smallCells : ℝ) := by
  rw [(eight_step c p other Y).1,(eight_step c p other Y).2,integral_step.2.1,integral_step.2.2]
  norm_num

end OM5.BundleFlux
