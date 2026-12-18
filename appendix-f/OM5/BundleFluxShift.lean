module
public import OM5.BundleFluxCaps

/-! The compact x,y,t witness at z=1/8. Compute its complete orbit in the
four transverse coordinates, its actual area-form pairing on the quotient
and its transverse intersections with the two measuring chains. -/
@[expose] public noncomputable section
namespace OM5.BundleFlux
open ModeInventory MeasureTheory Set
abbrev Label := Bool × Bool × Bool
abbrev Eighths := Fin 4 → ZMod 8

/-- Use eighths of a period in u,v,s,z. Bits are the σ label, Ω sheet,
and the sign of z. -/
def mark (l : Label) : Eighths :=
  ![if l.2.1 then 4 else 0,if l.2.1 then 4 else 0,if l.1 then 4 else 0,
    if l.2.2 then -(if l.2.1 then 3 else 1) else (if l.2.1 then 3 else 1)]

def normalAction (g : Generator) (q : Eighths) : Eighths :=
  match g with
  | .a => ![-q 0,q 1,-q 2+4,q 3]
  | .b => ![q 0,-q 1,-q 2,q 3]
  | .p => ![q 0,q 1,q 2,-q 3]
  | .omega => ![q 0+4,q 1+4,q 2+4,4-q 3]

def changeLabel (g : Generator) (l : Label) : Label :=
  match g with
  | .a => (!l.1,l.2)
  | .b => l
  | .p => (l.1,l.2.1,!l.2.2)
  | .omega => (!l.1,!l.2.1,l.2.2)

theorem mark_action (g : Generator) (l : Label) :
    normalAction g (mark l)=mark (changeLabel g l) := by
  rcases l with ⟨a,b,c⟩; cases g <;> cases a <;> cases b <;> cases c <;> decide

theorem mark_injective : Function.Injective mark := by decide +revert

def angle (k : ZMod 8) := (k.val:ℝ)/8
def onWallCycle (x y t : ℝ) (l : Label) : Seven :=
  let q := mark l
  ![x,y,angle (q 0),angle (q 1),t,angle (q 2),angle (q 3)]

def normalCoordinates (p : Seven) : Fin 4→UnitAddCircle :=
  ![(p 2:UnitAddCircle),(p 3:UnitAddCircle),(p 5:UnitAddCircle),(p 6:UnitAddCircle)]

private theorem intDiff {x y : ℝ} (h : x-y=(⌊x-y⌋:ℝ)) : (x:UnitAddCircle)=(y:UnitAddCircle) := by
  apply sub_eq_zero.mp
  change ((x-y:ℝ):UnitAddCircle)=0
  rw [AddCircle.coe_eq_zero_iff]
  exact ⟨⌊x-y⌋,by simpa [zsmul_eq_mul] using h.symm⟩

theorem ambient_orbit (g : Generator) (x y t : ℝ) (l : Label) :
    normalCoordinates (coverMap g (onWallCycle x y t l)) =
      normalCoordinates (onWallCycle 0 0 0 (changeLabel g l)) := by
  have zero : (0 : ZMod 8).val=0 := by decide
  have four : (4 : ZMod 8).val=4 := by decide
  have one : (1 : ZMod 8).val=1 := by decide
  have three : (3 : ZMod 8).val=3 := by decide
  have seven : (-1 : ZMod 8).val=7 := by decide
  have five : (-3 : ZMod 8).val=5 := by decide
  rcases l with ⟨s,w,p⟩
  funext j
  cases g <;> cases s <;> cases w <;> cases p <;> fin_cases j <;>
    apply intDiff <;> norm_num [normalCoordinates,coverMap,onWallCycle,mark,changeLabel,angle,zero,four,one,three,seven,five]

inductive Reach : Eighths→Prop where
  | start : Reach (mark (false,false,false))
  | step (g : Generator) {q : Eighths} : Reach q → Reach (normalAction g q)

theorem orbit_exact (q : Eighths) : Reach q ↔ q∈Set.range mark := by
  constructor
  · intro h
    induction h with
    | start => exact ⟨_,rfl⟩
    | step g h ih => obtain ⟨l,rfl⟩ := ih; exact ⟨_,(mark_action g l).symm⟩
  · rintro ⟨⟨s,w,p⟩,rfl⟩
    have step (g : Generator) (l : Label) (h : Reach (mark l)) : Reach (mark (changeLabel g l)) := by
      rw [←mark_action]; exact Reach.step g h
    have seed := Reach.start
    have other := step .a _ seed
    have both := step .omega _ seed
    have only := step .omega _ other
    cases s <;> cases w <;> cases p <;> first
      | exact seed | exact other | exact both | exact only
      | exact step .p _ seed | exact step .p _ other | exact step .p _ both | exact step .p _ only

theorem sheet_count : (Finset.univ.image mark).card=8 := by rw [Finset.card_image_of_injective _ mark_injective];decide

def lowerCut (l : Label) : Prop := (mark l 3).val<2
def shortCut (l : Label) : Prop := lowerCut l ∧ (mark l 2).val<4

/-- The diagonal t=s fixes t uniquely on each x,y,t sheet. The physical
lower z chamber meets just the labels s=0,1/2. The extra AB quotient
leaves exactly the s=0 intersection. -/
theorem intersections :
    (∀ l, lowerCut l ↔ l.2.1=false ∧ l.2.2=false) ∧
    (∀ l, shortCut l ↔ l=(false,false,false)) ∧
    ((Finset.univ : Finset Label).filter (fun l=>(mark l 3).val<2)).card=2 ∧
    ((Finset.univ : Finset Label).filter (fun l=>(mark l 3).val<2 ∧ (mark l 2).val<4)).card=1 := by
  unfold shortCut lowerCut; decide

abbrev Three := Fin 3 → ℝ
def xytPush (w : Three) : Seven := ![w 0,w 1,0,0,w 2,0,0]
def xytBasis (j : Fin 3) : Three := fun i=>if i=j then 1 else 0

/-- Pullback of dx∧dy∧f₄ to the witness sheet, including the Nil shear. -/
theorem witness_density (r : Seven) :
    (Matrix.of fun (i j : Fin 3)=>coframe r (xytPush (xytBasis j)) ((![0,1,4] : Fin 3→Fin 7) i)).det=1 := by
  rw [Matrix.det_fin_three]; simp [xytPush,xytBasis,coframe]

/-- The B deck glides the x coordinate of the first homogeneous witness
sheet by a half period. Exactly one of the two representatives lies in
the lower x chamber. -/
theorem witness_fundamental (x y t : ℝ) :
    firstHalf ((coverMap .b (onWallCycle x y t (false,false,false)) 0):UnitAddCircle) ↔
      ¬firstHalf (x:UnitAddCircle) := by exact half_toggle (x:UnitAddCircle)

theorem witness_pairing :
    (∫ x in (0:ℝ)..(1/2),∫ y in (0:ℝ)..1,∫ t in (0:ℝ)..1,
      (Matrix.of fun (i j : Fin 3)=>coframe (onWallCycle x y t (false,false,false)) (xytPush (xytBasis j))
        ((![0,1,4] : Fin 3→Fin 7) i)).det)=1/2 := by
  simp_rw [witness_density]; norm_num [smul_eq_mul]

end OM5.BundleFlux
