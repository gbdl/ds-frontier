module

public import OM5.MatchedSource

/-! Quotient pullback and symmetry projection for fibre-independent coefficient
fields in the invariant coframe, at N=4. Full seven-coordinate maps also retain
the Nil twist in the fibre coordinate. -/
@[expose] public noncomputable section

namespace OM5.ModeInventory
open MatchedSource UnitAddTorus

inductive Generator | a | b | p | omega deriving DecidableEq

abbrev Seven := Fin 7 → ℝ

/-- Coordinates are x,y,u,v,t,s,z. -/
def coverMap : Generator → Seven → Seven
  | .a, r => ![-r 0,r 1+1/2,-r 2,r 3,-r 4+1,-r 5+1/2,r 6]
  | .b, r => ![r 0+1/2,-r 1,r 2,-r 3,-r 4+2*r 1,-r 5,r 6]
  | .p, r => ![r 0,r 1,r 2,r 3,r 4,r 5,-r 6]
  | .omega, r => ![r 0,r 1,r 2+1/2,r 3+1/2,r 4+1/2,r 5+1/2,1/2-r 6]

def tangent : Generator → Seven → Seven
  | .a, w => ![-w 0,w 1,-w 2,w 3,-w 4,-w 5,w 6]
  | .b, w => ![w 0,-w 1,w 2,-w 3,-w 4+2*w 1,-w 5,w 6]
  | .p, w | .omega, w => ![w 0,w 1,w 2,w 3,w 4,w 5,-w 6]

theorem affine_ray (g : Generator) (r w : Seven) (v : ℝ) :
    coverMap g (r+v • w) = coverMap g r + v • tangent g w := by
  funext i; cases g <;> fin_cases i <;> simp [coverMap,tangent] <;> ring

/-- Covectors in order dx,dy,du,dv,dt+4xdy,ds,dz. -/
def coframe (r w : Seven) : Seven := ![w 0,w 1,w 2,w 3,w 4+4*r 0*w 1,w 5,w 6]

def flipSlot : Generator → Fin 7 → Bool
  | .a => ![true,false,true,false,true,true,false]
  | .b => ![false,true,false,true,true,true,false]
  | .p | .omega => ![false,false,false,false,false,false,true]

def signed {A : Type*} [Neg A] (b : Bool) (x : A) : A := if b then -x else x

theorem coframe_pullback (g : Generator) (r w : Seven) (i : Fin 7) :
    coframe (coverMap g r) (tangent g w) i = signed (flipSlot g i) (coframe r w i) := by
  cases g <;> fin_cases i <;> simp [coframe,coverMap,tangent,signed,flipSlot] <;> ring

/-- Integer Nil deck translation. The t component is shifted by -4 lₓ y. -/
def deck (l : Fin 7 → ℤ) (r : Seven) := fun i =>
  r i + l i - if i=4 then 4*l 0*r 1 else 0
def deckTangent (l : Fin 7 → ℤ) (w : Seven) := fun i =>
  w i - if i=4 then 4*l 0*w 1 else 0

theorem coframe_deck (l : Fin 7 → ℤ) (r w : Seven) :
    coframe (deck l r) (deckTangent l w) = coframe r w := by
  funext i; fin_cases i <;> simp [coframe,deck,deckTangent]; ring

/-- Intrinsic C₃ parity on P and Ω. A component also carries the product of its
coframe parities. Metric and independent warp components use intrinsic parity false. -/
def cParity : Generator → Bool
  | .a | .b => false
  | .p | .omega => true

def componentParity (intrinsic : Generator → Bool) (slots : List (Fin 7)) (g : Generator) :=
  slots.foldr (fun i p => xor (flipSlot g i) p) (intrinsic g)

def baseIdx : Fin 5 → Fin 7 := ![0,1,2,3,6]

def shifted : Generator → Fin 5 → Bool
  | .a => ![false,true,false,false,false]
  | .b => ![true,false,false,false,false]
  | .p => ![false,false,false,false,false]
  | .omega => ![false,false,true,true,true]

def half : UnitAddCircle := ((1/2 : ℝ) : UnitAddCircle)

private theorem half_double : half+half=0 := by
  unfold half; rw [← QuotientAddGroup.mk_add]; norm_num

private theorem neg_half : -half=half := neg_eq_of_add_eq_zero_right half_double

def offset (g : Generator) (i : Fin 5) : UnitAddCircle := if shifted g i then half else 0

def baseFlip (g : Generator) {A : Type*} [Neg A] (x : Fin 5 → A) :=
  fun i => signed (flipSlot g (baseIdx i)) (x i)

def act (g : Generator) (x : Space) := baseFlip g x + offset g

def basePoint (r : Seven) : Space := fun i => (r (baseIdx i) : UnitAddCircle)

theorem acts_on_base (g : Generator) (r : Seven) :
    basePoint (coverMap g r) = act g (basePoint r) := by
  funext i; cases g <;> fin_cases i <;>
    simp [basePoint,coverMap,act,baseFlip,offset,shifted,signed,flipSlot,baseIdx,half,
      QuotientAddGroup.mk_add,QuotientAddGroup.mk_neg, sub_eq_add_neg,add_comm]

private theorem signed_invol {A : Type*} [InvolutiveNeg A] (b : Bool) (v : A) :
    signed b (signed b v) = v := by cases b <;> simp [signed]

private theorem signed_comm {A : Type*} [Neg A] (a b : Bool) (v : A) :
    signed a (signed b v) = signed b (signed a v) := by cases a <;> cases b <;> rfl

private theorem signed_add {A : Type*} [AddCommGroup A] (b : Bool) (u v : A) :
    signed b (u+v) = signed b u + signed b v := by cases b <;> simp [signed,add_comm]

private theorem signed_offset (g : Generator) (i : Fin 5) (b : Bool) :
    signed b (offset g i) = offset g i := by
  cases b <;> cases h : shifted g i <;> simp [signed,offset,h,neg_half]

theorem act_invol (g : Generator) (x : Space) : act g (act g x) = x := by
  funext i
  simp only [act,Pi.add_apply,baseFlip,signed_add,signed_offset,signed_invol,add_assoc]
  cases h : shifted g i <;> simp [offset,h,half_double]

theorem act_comm (g j : Generator) (x : Space) : act g (act j x) = act j (act g x) := by
  funext i
  simp only [act,Pi.add_apply,baseFlip,signed_add,signed_offset]
  rw [signed_comm]; abel

/-- Signed tensor/form-slot pullback on coefficients. -/
def pull (χ : Generator → Bool) (g : Generator) (f : Space → ℂ) (x : Space) :=
  signed (χ g) (f (act g x))

def invariant (χ : Generator → Bool) (f : Space → ℂ) := ∀ g, pull χ g f = f

private theorem pull_invol (χ : Generator → Bool) (g : Generator) (f : Space → ℂ) :
    pull χ g (pull χ g f) = f := by funext x; simp [pull,act_invol,signed_invol]
private theorem pull_comm (χ : Generator → Bool) (g j : Generator) (f : Space → ℂ) :
    pull χ g (pull χ j f) = pull χ j (pull χ g f) := by
  funext x; simp only [pull]; rw [signed_comm,act_comm]

def average (χ : Generator → Bool) (g : Generator) (f : Space → ℂ) (x : Space) :=
  (f x + pull χ g f x)/2

private theorem pull_average (χ : Generator → Bool) (g j : Generator) (f : Space → ℂ) :
    pull χ g (average χ j f) = average χ j (pull χ g f) := by
  funext x
  simp only [pull,average]
  rw [act_comm j g]
  cases χ g <;> cases χ j <;> simp [signed] <;> ring

private theorem avg_fixed (χ : Generator → Bool) (g : Generator) (f : Space → ℂ) :
    pull χ g (average χ g f) = average χ g f := by
  rw [pull_average]
  funext x
  simp only [average,pull_invol,add_comm]

private theorem avg_of_fixed {χ : Generator → Bool} {f : Space → ℂ} {g : Generator}
    (h : pull χ g f = f) : average χ g f = f := by
  funext x; simp [average,h]

def projection (χ : Generator → Bool) (f : Space → ℂ) :=
  average χ .a (average χ .b (average χ .p (average χ .omega f)))

theorem projection_invariant (χ : Generator → Bool) (f : Space → ℂ) : invariant χ (projection χ f) := by
  intro g
  cases g <;> unfold projection <;> first
    | apply avg_fixed
    | rw [pull_average,avg_fixed]
    | rw [pull_average,pull_average,avg_fixed]
    | rw [pull_average,pull_average,pull_average,avg_fixed]

theorem projection_eq_iff (χ : Generator → Bool) (f : Space → ℂ) :
    projection χ f = f ↔ invariant χ f := by
  constructor
  · intro he; exact he ▸ projection_invariant χ f
  · intro h; simp only [projection,avg_of_fixed (h _)]

theorem projection_idempotent (χ : Generator → Bool) (f : Space → ℂ) :
    projection χ (projection χ f) = projection χ f :=
  (projection_eq_iff ..).2 (projection_invariant χ f)

private theorem char_add (n : Mode) (x y : Space) :
    mFourier n (x+y) = mFourier n x * mFourier n y := by
  simp [mFourier,smul_add,AddCircle.toCircle_add,Finset.prod_mul_distrib]

theorem fourier_pullback (g : Generator) (n : Mode) (x : Space) :
    mFourier n (act g x) = mFourier n (offset g) * mFourier (baseFlip g n) x := by
  rw [act,char_add,mul_comm]
  congr 1
  simp only [mFourier,ContinuousMap.coe_mk]
  apply Finset.prod_congr rfl
  intro i _
  cases h : flipSlot g (baseIdx i) <;> simp [baseFlip,signed,h,fourier_apply]

/-- Projection of all band-limited polynomials is exactly the quotient-invariant
part of that represented band, provided the band is stable under the generators. -/
def PolynomialOn (S : Finset Mode) (f : Space → ℂ) :=
  ∃ a : Mode → ℂ, ∀ x, f x = ∑ n ∈ S, a n * mFourier n x

theorem invariant_band_coverage (χ : Generator → Bool) (S : Finset Mode) (f : Space → ℂ)
    (hf : PolynomialOn S f) :
    invariant χ f ↔ ∃ q : Space → ℂ, PolynomialOn S q ∧ projection χ q = f := by
  constructor
  · intro h; exact ⟨f,hf,(projection_eq_iff ..).2 h⟩
  · rintro ⟨q,_,rfl⟩; exact projection_invariant χ q

end OM5.ModeInventory
