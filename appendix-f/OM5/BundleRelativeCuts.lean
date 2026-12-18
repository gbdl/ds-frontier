module
public import OM5.BundleFluxTorus

/-! Integer normal-coordinate lifts with equivariant choices at the
cut. Floors of adjacent vertices give integral winding cochains on any
lifted singular edge, without a transversality assumption on vertices. -/
@[expose] public noncomputable section
namespace OM5.BundleRelative
open ModeInventory BundleFlux
open scoped Classical

def cuts (l : Label) : Fin 4 → ℝ :=
  ![if l.2.1 then 1/2 else 0, if l.2.1 then 1/2 else 0,
    if l.1 then 1/2 else 0, (if l.2.2 then -1 else 1)*(if l.2.1 then 3/8 else 1/8)]

def displacement (l : Label) (i : Fin 4) (p : Seven) := p (transverseAxes i)-cuts l i

def flipAxis (g : Generator) (i : Fin 4) := flipSlot g (transverseAxes i)

theorem displacement_action (g : Generator) (l : Label) (i : Fin 4) :
    ∃k : ℤ, ∀p, displacement (changeLabel g l) i (coverMap g p) =
      signed (flipAxis g i) (displacement l i p) + k := by
  rcases l with ⟨a,b,c⟩
  cases g <;> cases a <;> cases b <;> cases c <;> fin_cases i <;>
    first | (use 0; intro p; norm_num [displacement, cuts, transverseAxes, coverMap, changeLabel, flipAxis, flipSlot, signed] <;> ring_nf <;> done)
          | (use 1; intro p; norm_num [displacement, cuts, transverseAxes, coverMap, changeLabel, flipAxis, flipSlot, signed] <;> ring_nf <;> done)
          | (use -1; intro p; norm_num [displacement, cuts, transverseAxes, coverMap, changeLabel, flipAxis, flipSlot, signed] <;> ring_nf <;> done)

def uFlip (l : Label) := xor l.1 l.2.1
def vFlip (l : Label) (x : ℝ) : Bool :=
  decide (firstHalf ((signed (uFlip l) x : ℝ) : UnitAddCircle))

def tie (l : Label) (i : Fin 4) (x : ℝ) : Bool :=
  ![uFlip l, vFlip l x, xor (uFlip l) (vFlip l x), xor l.2.1 l.2.2] i

theorem vFlip_shift (l : Label) (x : ℝ) : vFlip l (x+1/2)= !(vFlip l x) := by
  have negHalf : -(halfTurn:UnitAddCircle)=halfTurn := neg_eq_of_add_eq_zero_left halfTurn_twice
  have shift (b : Bool) : ((signed b (x+1/2) : ℝ):UnitAddCircle)=
      ((signed b x : ℝ):UnitAddCircle)+halfTurn := by
    cases b
    · rfl
    · change (-((x:UnitAddCircle)+halfTurn))= -(x:UnitAddCircle)+halfTurn
      rw [neg_add,negHalf]
  unfold vFlip
  rw [shift,half_toggle]
  simp

theorem tie_action (g : Generator) (l : Label) (i : Fin 4) (p : Seven) :
    tie (changeLabel g l) i (coverMap g p 0)=xor (flipAxis g i) (tie l i (p 0)) := by
  have ha (l : Label) (x : ℝ) : vFlip (changeLabel .a l) (-x)=vFlip l x := by
    rcases l with ⟨a,b,c⟩; cases a <;> cases b <;> simp [vFlip,uFlip,changeLabel,signed]
  have ho (l : Label) (x : ℝ) : vFlip (changeLabel .omega l) x=vFlip l x := by
    rcases l with ⟨a,b,c⟩; cases a <;> cases b <;> rfl
  have hp (l : Label) (x : ℝ) : vFlip (changeLabel .p l) x=vFlip l x := by rfl
  have hb (l : Label) (x : ℝ) : vFlip l (x+2⁻¹)= !(vFlip l x) := by simpa using vFlip_shift l x
  cases g <;> fin_cases i <;>
    simp only [tie,coverMap,Matrix.cons_val_zero,Matrix.cons_val_one,Matrix.cons_val_two,
      Matrix.cons_val_fin_one,Matrix.cons_val_three,ha,ho,hp]
  all_goals
    rcases l with ⟨a,b,c⟩
    cases a <;> cases b <;> cases c <;>
      simp [flipAxis,transverseAxes,flipSlot,changeLabel,uFlip,hb]

theorem tie_deck (j : Fin 7→ℤ) (l : Label) (i : Fin 4) (p : Seven) :
    tie l i (deck j p 0)=tie l i (p 0) := by
  have v : vFlip l (p 0+j 0)=vFlip l (p 0) := by
    unfold vFlip
    have h : ((signed (uFlip l) (p 0+j 0):ℝ):UnitAddCircle)=
        ((signed (uFlip l) (p 0):ℝ):UnitAddCircle) := by
      cases uFlip l <;> simp [signed]
    rw [h]
  simp [deck,tie,v]

/-- The two conventions agree off the integer cuts. At a cut the Boolean
chooses its side. Flipping both the coordinate and the side negates edge
differences. -/
def liftAt (b : Bool) (v : ℝ) : ℤ := if b then -⌊-v⌋-1 else ⌊v⌋

theorem lift_translate (b : Bool) (v : ℝ) (k : ℤ) :
    liftAt b (v+k)=liftAt b v+k := by
  cases b <;> simp [liftAt,neg_add,←Int.cast_neg,Int.floor_add_intCast] <;> omega

theorem lift_reflect (s b : Bool) (v : ℝ) :
    liftAt (xor s b) (signed s v)=signed s (liftAt b v)-(if s then 1 else 0) := by
  cases s <;> cases b <;> simp [liftAt,signed]

def height (l : Label) (i : Fin 4) (p : Seven) : ℤ :=
  liftAt (tie l i (p 0)) (displacement l i p)

def edge (l : Label) (i : Fin 4) (p q : Seven) : ℤ := height l i q-height l i p

theorem edge_glue (g : Generator) (l : Label) (i : Fin 4) (p q : Seven) :
    edge (changeLabel g l) i (coverMap g p) (coverMap g q)=signed (flipAxis g i) (edge l i p q) := by
  obtain ⟨k,h⟩:=displacement_action g l i
  simp only [edge,height,tie_action,h,lift_translate,lift_reflect]
  cases flipAxis g i <;> simp [signed] <;> omega

theorem edge_deck (j : Fin 7→ℤ) (l : Label) (i : Fin 4) (p q : Seven) :
    edge l i (deck j p) (deck j q)=edge l i p q := by
  have d (r : Seven) : displacement l i (deck j r)=displacement l i r+j (transverseAxes i) := by
    fin_cases i <;> simp [displacement,deck,transverseAxes] <;> ring
  simp only [edge,height,tie_deck,d,lift_translate]
  omega

end OM5.BundleRelative
