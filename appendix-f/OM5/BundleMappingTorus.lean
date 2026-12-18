module
public import OM5.PhysicalWall

/-! Explicit bar cycle and flat line-character pairings on the mapping
torus of minus the identity on the two-torus. The last deck coordinate
counts mapping circles, so the special wall has σ shift one half per turn.
One unit in the first coordinate on the triple cover means three u turns. -/
@[expose] public noncomputable section
namespace OM5.BundleMapping

structure Deck where
  u : ℤ
  v : ℤ
  s : ℤ
  deriving DecidableEq, Repr

def sign (z : ℤ) : ℤ := if z%2=0 then 1 else -1

theorem sign_add (i j : ℤ) : sign (i+j)=sign i*sign j := by
  unfold sign
  split_ifs <;> first | rfl | omega

theorem sign_neg (i : ℤ) : sign (-i)=sign i := by
  unfold sign
  split_ifs <;> first | rfl | omega

theorem sign_sq (i : ℤ) : sign i*sign i=1 := by
  unfold sign
  split <;> norm_num

def compose (g h : Deck) : Deck :=
  ⟨g.u+sign g.s*h.u,g.v+sign g.s*h.v,g.s+h.s⟩

def inverse (g : Deck) : Deck := ⟨-sign g.s*g.u,-sign g.s*g.v,-g.s⟩

instance : Group Deck where
  mul := compose
  one := ⟨0,0,0⟩
  inv := inverse
  mul_assoc g h k := by
    change compose (compose g h) k=compose g (compose h k)
    simp only [compose,sign_add]; congr 1 <;> ring
  one_mul g := by change compose ⟨0,0,0⟩ g=g; cases g; simp [compose,sign]
  mul_one g := by change compose g ⟨0,0,0⟩=g; cases g; simp [compose]
  inv_mul_cancel g := by change compose (inverse g) g=⟨0,0,0⟩; simp [inverse,compose,sign_neg]

def tripleU : Deck →* Deck where
  toFun g := ⟨3*g.u,g.v,g.s⟩
  map_one' := rfl
  map_mul' g h := by change Deck.mk (3*(compose g h).u) (compose g h).v (compose g h).s=compose _ _; simp [compose]; ring

def doubleBase (g : Deck) : Deck := ⟨g.u,g.v,2*g.s⟩

theorem double_law (a b c x y z : ℤ) :
    doubleBase ⟨a+x,b+y,c+z⟩=doubleBase ⟨a,b,c⟩*doubleBase ⟨x,y,z⟩ := by
  change _=compose _ _; simp [doubleBase,compose,sign]; ring

theorem triple_sheets (g : Deck) : ∃! j : Fin 3,∃h, g=(⟨(j:ℕ),0,0⟩ : Deck)*tripleU h := by
  have a : 0≤g.u%3 := Int.emod_nonneg _ (by decide)
  have b : g.u%3<3 := Int.emod_lt_of_pos _ (by decide)
  let j : Fin 3 := ⟨(g.u%3).toNat,by omega⟩
  have val : ((j:ℕ):ℤ)=g.u%3 := by dsimp [j]; omega
  refine ⟨j,⟨⟨g.u/3,g.v,g.s⟩,?_⟩,?_⟩
  · cases g with
    | mk x y t =>
      change Deck.mk x y t=compose _ _
      simp only [compose,sign,Int.zero_emod,ite_true,one_mul,zero_add,MonoidHom.coe_mk,OneHom.coe_mk,tripleU] at *
      congr 1 <;> omega
  · rintro i ⟨h,eq⟩
    have e := congrArg Deck.u eq
    change g.u=(i:ℕ)+sign 0*(3*h.u) at e
    simp [sign] at e
    apply Fin.ext
    omega

abbrev Word := Deck × Deck × Deck

def x : Deck := ⟨-1,0,0⟩
def y : Deck := ⟨0,-1,0⟩
def z : Deck := ⟨0,0,-1⟩
def xyTop : Deck := ⟨1,1,-1⟩
def xTop : Deck := ⟨1,0,-1⟩
def yTop : Deck := ⟨0,1,-1⟩

/-- The six tetrahedra in one oriented fundamental parallelepiped, given
by their consecutive deck edges. The order of vertices also agrees across
the identified faces. -/
def chain {A : Type*} [AddCommGroup A] (F : Deck→Deck→Deck→A) : A :=
  -F x y xyTop+F y x xyTop-F x xTop y+F y yTop x-F z x y+F z y x

def d2 {A : Type*} [AddCommGroup A] (F : Deck→Deck→A) (g h k : Deck) : A :=
  F h k-F (g*h) k+F g (h*k)-F g h

/-- It is a cycle in the ordinary, unnormalized bar complex: boundary
terms cancel for every two-cochain, including degenerate faces. -/
theorem cycle {A : Type*} [AddCommGroup A] (F : Deck→Deck→A) : chain (d2 F)=0 := by
  change -(_-_+_-_)+(_-_+_-_)-(_-_+_-_)+(_-_+_-_)-(_-_+_-_)+(_-_+_-_)=_
  dsimp only [HMul.hMul,Mul.mul,compose,x,y,z,xTop,yTop,xyTop,sign]
  norm_num
  abel

structure Weight where
  u : ℤ
  v : ℤ
  deriving DecidableEq, Repr

def coeff (w : Weight) (g : Deck) : ℤ := w.u*g.u+w.v*g.v

/-- A real lift of a flat eigenline character. The base holonomy may be
any phase while the two fibre signs are fixed by integral weights. -/
def lift (w : Weight) (t : ℝ) (g : Deck) : ℝ := coeff w g/2+t*g.s

def parity (g : Deck) := g.s%2

def bock (w : Weight) (g h : Deck) : ℤ := parity g*coeff w h

theorem twice_parity (g : Deck) : 2*parity g=1-sign g.s := by
  unfold parity sign; split <;> omega

theorem coeff_mul (w : Weight) (g h : Deck) : coeff w (g*h)=coeff w g+sign g.s*coeff w h := by
  change coeff w (compose g h)=_; unfold coeff compose; ring

theorem lift_delta (w : Weight) (t : ℝ) (g h : Deck) :
    lift w t g+lift w t h-lift w t (g*h)=bock w g h := by
  have p := congrArg (fun a : ℤ=>(a:ℝ)) (twice_parity g)
  simp only [Int.cast_mul,Int.cast_ofNat,Int.cast_sub,Int.cast_one] at p
  unfold lift bock
  rw [coeff_mul]
  change _+_-((↑(coeff w g+sign g.s*coeff w h))/2+t*↑(g.s+h.s))=_
  push_cast
  nlinarith only [congrArg (fun a : ℝ=>a*(coeff w h)) p]

def character (w : Weight) (t : ℝ) (g : Deck) : AddCircle (1:ℝ) := ↑(lift w t g)

theorem character_mul (w : Weight) (t : ℝ) (g h : Deck) :
    character w t (g*h)=character w t g+character w t h := by
  have l := lift_delta w t g h
  rw [character,character,character,←QuotientAddGroup.mk_add]
  rw [show lift w t (g*h)=lift w t g+lift w t h-(bock w g h) by linarith]
  simp [sub_eq_add_neg,AddCircle.coe_add,AddCircle.coe_neg]

theorem bock_closed (w : Weight) (g h k : Deck) :
    d2 (bock w) g h k=0 := by
  have p := lift_delta w 0 g h
  have q := lift_delta w 0 (g*h) k
  have r := lift_delta w 0 g (h*k)
  have s := lift_delta w 0 h k
  rw [mul_assoc] at q
  unfold d2
  exact_mod_cast (show (bock w h k:ℝ)-(bock w (g*h) k:ℝ)+(bock w g (h*k):ℝ)-(bock w g h:ℝ)=0 by linarith only [p,q,r,s])

def cup (w v : Weight) (t : ℝ) (g h k : Deck) := lift w t g*(bock v h k:ℝ)

/-- The Alexander--Whitney product of each flat line logarithm with the
integral Bockstein of the second line evaluates to the torsion pairing. -/
theorem pairing (w v : Weight) (t : ℝ) :
    chain (cup w v t)=((w.v:ℝ)*v.u-w.u*v.v)/2 := by
  simp [chain,cup,lift,bock,parity,coeff,x,y,z,xTop,yTop,xyTop]
  ring

theorem fibre_pairings :
    chain (cup ⟨1,0⟩ ⟨1,0⟩ 0)=0 ∧ chain (cup ⟨0,1⟩ ⟨0,1⟩ 0)=0 ∧
    chain (cup ⟨0,1⟩ ⟨1,0⟩ 0)=1/2 ∧ chain (cup ⟨1,0⟩ ⟨0,1⟩ 0)= -(1/2) := by
  norm_num [pairing]

def lines (j : ℤ) : Fin 3 → Weight := ![⟨1,j⟩,⟨0,-j⟩,⟨-1,0⟩]

/-- The elementary symmetric differential cup polynomial for three flat
toral lines, evaluated on the explicit chain. -/
def flatC2 (j : ℤ) (t : Fin 3→ℝ) :=
  chain (cup (lines j 0) (lines j 1) (t 0))+chain (cup (lines j 0) (lines j 2) (t 0))+
  chain (cup (lines j 1) (lines j 2) (t 1))

theorem magnetic_pairing (j : ℤ) (t : Fin 3→ℝ) : flatC2 j t=(j:ℝ)/2 := by simp [flatC2,pairing,lines];ring

end OM5.BundleMapping
