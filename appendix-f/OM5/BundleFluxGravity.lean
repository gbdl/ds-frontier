module
public import OM5.BundleFluxDomains
public import OM5.Homogeneous

/-! Homogeneous intrinsic six-dimensional wall metric, its orthonormal
coframe and the pullback of its Levi--Civita connection to the diagonal
three-cycle. The shears a,b,c include their signs and numerical factors. -/
@[expose] public noncomputable section
namespace OM5.BundleFluxGravity
open Homogeneous
abbrev Six := Fin 6→ℝ
abbrev Three := Fin 3→ℝ
abbrev M6 := Matrix (Fin 6) (Fin 6) ℝ

def δ (i j : Fin 6) : ℝ := if i=j then 1 else 0

def θ (L : Lengths) (a b c x : ℝ) (v : Six) : Six :=
  ![L.X*v 0,L.Y*v 1,L.U*(v 2+a*v 0),L.V*(v 3+b*v 1),L.F*(v 4+4*x*v 1+c*v 5),L.W*v 5]

def dual (L : Lengths) (a b c x : ℝ) (v : Six) : Six :=
  ![v 0/L.X,v 1/L.Y,v 2/L.U-a*v 0/L.X,v 3/L.V-b*v 1/L.Y,
    v 4/L.F-4*x*v 1/L.Y-c*v 5/L.W,v 5/L.W]

def gram (L : Lengths) (a b c x : ℝ) (v w : Six) :=
  ∑i,θ L a b c x v i*θ L a b c x w i

theorem frame (L : Lengths) (h : L.Positive) (a b c x : ℝ) (v : Six) :
    θ L a b c x (dual L a b c x v)=v ∧ dual L a b c x (θ L a b c x v)=v := by
  obtain ⟨X,Y,U,V,F,W,_⟩:=h
  constructor <;> funext i <;> fin_cases i <;> simp [θ,dual] <;>
    field_simp [X.ne',Y.ne',U.ne',V.ne',F.ne',W.ne'] <;> ring

theorem metric_formula (L : Lengths) (a b c x : ℝ) (v w : Six) :
    gram L a b c x v w = L.X^2*v 0*w 0+L.Y^2*v 1*w 1+
      L.U^2*(v 2+a*v 0)*(w 2+a*w 0)+L.V^2*(v 3+b*v 1)*(w 3+b*w 1)+
      L.F^2*(v 4+4*x*v 1+c*v 5)*(w 4+4*x*w 1+c*w 5)+L.W^2*v 5*w 5 := by
  simp [gram,θ,Fin.sum_univ_succ];ring

def metric (L : Lengths) (a b c x : ℝ) : M6 := Matrix.of fun i j=>gram L a b c x (δ i) (δ j)

def dmetric (L : Lengths) (a b c x : ℝ) (i j l : Fin 6) :=
  deriv (fun t:ℝ=>metric L a b c (x+t*δ i 0) j l) 0

def christoffel (L : Lengths) (a b c x : ℝ) :=
  PhysicalWall.connection (metric L a b c x)⁻¹ (dmetric L a b c x)

theorem spectator_rows (L : Lengths) (a b c x : ℝ) (i j k : Fin 6) (hi : i=2 ∨ i=3) :
    dmetric L a b c x i j k=0 ∧ dmetric L a b c x j i k=0 ∧ dmetric L a b c x j k i=0 := by
  rcases hi with rfl|rfl <;>
    simp [dmetric,metric,metric_formula,δ] 

theorem spectator_christoffel (L : Lengths) (a b c x : ℝ) (i j k : Fin 6) (hi : i=2 ∨ i=3) :
    christoffel L a b c x i j k=0 := by
  unfold christoffel PhysicalWall.connection
  have e (l : Fin 6) := spectator_rows L a b c x i j l hi
  have f (l : Fin 6) := spectator_rows L a b c x i l j hi
  simp only [fun l=>(e l).1,fun l=>(e l).2.1,fun l=>(f l).2.1,add_zero,sub_self,mul_zero,
    Finset.sum_const_zero,zero_div]

/-- Covariant derivative of the orthonormal frame in coordinate direction
i, contracted with the dual coframe. This includes the derivative of the frame. -/
def spin (L : Lengths) (a b c x : ℝ) (i : Fin 6) : M6 :=
  Matrix.of fun A B=>θ L a b c x (fun k=>
    deriv (fun t:ℝ=>dual L a b c (x+t*δ i 0) (δ B) k) 0+
    ∑j,christoffel L a b c x i j k*dual L a b c x (δ B) j) A

theorem spectator_spin (L : Lengths) (a b c x : ℝ) (i : Fin 6) (hi : i=2 ∨ i=3) :
    spin L a b c x i=0 := by
  have n : δ i 0=0 := by rcases hi with rfl|rfl <;> simp [δ]
  ext A B
  simp only [spin,Matrix.of_apply,n,mul_zero,add_zero,deriv_const,
    fun j k=>spectator_christoffel L a b c x i j k hi,zero_mul,Finset.sum_const_zero]
  fin_cases A <;> simp [θ]

/-- Constant-x submanifold parameterized by u,v and t=s=σ. -/
def restriction (L : Lengths) (a b c x : ℝ) (w : Three) : M6 :=
  w 0 • spin L a b c x 2+w 1 • spin L a b c x 3+w 2 • (spin L a b c x 4+spin L a b c x 5)

theorem single_leg (L : Lengths) (a b c x : ℝ) (w : Three) :
    restriction L a b c x w=w 2 • (spin L a b c x 4+spin L a b c x 5) := by
  simp [restriction,spectator_spin L a b c x 2 (Or.inl rfl),spectator_spin L a b c x 3 (Or.inr rfl)]

/-- Chern--Simons on three commuting coordinate vector fields, using
actual component derivatives in the chosen frame. -/
def derivative (A : Three→Fin 3→M6) (r : Three) (i j : Fin 3) : M6 := Matrix.of fun k l=>
  deriv (fun t:ℝ=>A (Function.update r i (r i+t)) j k l) 0

def csDensity (A : Three→Fin 3→M6) (r : Three) :=
  let Ω := A r
  let d := derivative A r
  let t (i j k : Fin 3) := (Ω i*(d j k-d k j+(2/3:ℝ) • (Ω j*Ω k-Ω k*Ω j))).trace
  t 0 1 2+t 1 2 0+t 2 0 1

def cyclePotential (L : Lengths) (a b c x : ℝ) (_ : Three) (i : Fin 3) : M6 :=
  restriction L a b c x (fun j=>if i=j then 1 else 0)

theorem generic_gravitational_density (L : Lengths) (a b c x : ℝ) (r : Three) :
    csDensity (cyclePotential L a b c x) r=0 := by
  have z (i j : Fin 3) : derivative (cyclePotential L a b c x) r i j=0 := by
    ext k l; simp [derivative,cyclePotential]
  simp [csDensity,z,cyclePotential,single_leg]

/-- One real representative in the frame on the whole unit-period
torus. All three unit translations have identity tangent and preserve
the coframe, since x and y are fixed. -/
theorem generic_integral (L : Lengths) (a b c x : ℝ) :
    (∫ u in (0:ℝ)..1, ∫ v in (0:ℝ)..1, ∫ σ in (0:ℝ)..1,
      csDensity (cyclePotential L a b c x) ![u,v,σ])=0 := by
  simp [generic_gravitational_density]

theorem translated_frame (L : Lengths) (a b c : ℝ) (r v : ModeInventory.Seven)
    (k : Fin 7→ℤ) (hx : k 0=0) :
    θ L a b c (ModeInventory.deck k r 0) (fun i=>ModeInventory.deckTangent k v i.castSucc)=
      θ L a b c (r 0) (fun i=>v i.castSucc) := by
  simp [ModeInventory.deck,ModeInventory.deckTangent,hx]

end OM5.BundleFluxGravity
