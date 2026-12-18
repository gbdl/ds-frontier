module
public import OM5.ModeInventory
public import OM5.PhysicalWall
public import Mathlib.LinearAlgebra.Matrix.Determinant.Basic

/-! Pullback of the homogeneous four-form to the diagonal circle at fixed
x,y, including the arbitrary transverse four-form. Coordinates in the
sweep are u,v,σ,z. -/
@[expose] public noncomputable section
namespace OM5.BundleFlux
open ModeInventory
abbrev Four := Fin 4 → ℝ

def embed (x y : ℝ) (r : Four) : Seven := ![x,y,r 0,r 1,r 2,r 2,r 3]
def push (w : Four) : Seven := ![0,0,w 0,w 1,w 2,w 2,w 3]

theorem embed_ray (x y : ℝ) (r w : Four) (t : ℝ) :
    embed x y (r+t • w)=embed x y r+t • push w := by
  funext i; fin_cases i <;> simp [embed,push]

def exchange (r : Four) : Four := ![r 0+1/2,r 1+1/2,r 2+1/2,1/2-r 3]
def glide (r : Four) : Four := ![-r 0,-r 1,r 2+1/2,r 3]

theorem exchange_embedding (x y : ℝ) (r : Four) :
    coverMap .omega (embed x y r)=embed x y (exchange r) := by
  funext i; fin_cases i <;> rfl

/-- A∘B sends the special lift to the same swept fibre after the integer
x-deck correction, including its compensating central translation. -/
theorem glide_embedding (r : Four) :
    deck (![1,0,0,0,1,0,0] : Fin 7→ℤ)
      (coverMap .a (coverMap .b (embed (1/4) (1/4) r))) =
      embed (1/4) (1/4) (glide r) := by
  funext i; fin_cases i <;> norm_num [deck,coverMap,embed,glide] <;> ring

/-- On the generic reference lift x=y=0 the four glide images occupy
distinct base points modulo the integer x,y translations. -/
def basePhases (w : Seven) : UnitAddCircle × UnitAddCircle := (w 0,w 1)

theorem generic_base (r : Four) :
    let e := embed 0 0 r
    ([basePhases e,basePhases (coverMap .a e),basePhases (coverMap .b e),
       basePhases (coverMap .a (coverMap .b e))]).Nodup := by
  intro e
  let h : UnitAddCircle := ((1/2:ℝ):UnitAddCircle)
  have n : h≠0 := fun eq=> (by norm_num : (1/2:ℝ)≠0) ((AddCircle.coe_eq_zero_iff_of_mem_Ico
    (by norm_num : (1/2:ℝ)∈Set.Ico 0 1)).mp eq)
  have h2 : h+h=0 := by
    change ((1/2+1/2 : ℝ):UnitAddCircle)=0
    norm_num [AddCircle.coe_period]
  have neg : -h=h := neg_eq_of_add_eq_zero_left h2
  have eq : [basePhases e,basePhases (coverMap .a e),basePhases (coverMap .b e),
       basePhases (coverMap .a (coverMap .b e))]=[(0,0),(0,h),(h,0),(-h,h)] := by
    dsimp [e,basePhases,embed,coverMap,h]; simp only [Matrix.cons_val_zero, Matrix.cons_val_one,
      add_zero,zero_add,neg_zero]
  rw [eq,neg]
  simp only [List.nodup_cons,List.mem_cons,List.not_mem_nil,or_false,List.nodup_nil,
    Prod.mk.injEq,not_or,not_and,true_and,and_true,not_false_eq_true,n,Ne.symm n]
  tauto

/-- All eight possible homogeneous components with dz, in the three
planes (dx,du), (dy,dv), (f₄,ds). Only two can contribute on the sweep. -/
abbrev Components := Bool → Bool → Bool → ℝ
def indices (i j h : Bool) : Fin 4 → Fin 7 :=
  ![if i then 2 else 0,if j then 3 else 1,if h then 5 else 4,6]

def blade (i j h : Bool) (r : Seven) (columns : Fin 4 → Seven) :=
  (Matrix.of (fun a b => coframe r (columns b) (indices i j h a))).det

def fourForm (coeff : Components) (r : Seven) (columns : Fin 4→Seven) :=
  ∑ i,∑ j,∑ h,coeff i j h*blade i j h r columns

def jac (v : Fin 4 → Four) := (Matrix.of (fun i j=>v j i)).det

theorem blade_pullback (i j h : Bool) (r : Seven) (v : Fin 4→Four) :
    blade i j h r (fun n=>push (v n))=(if i && j then jac v else 0) := by
  cases i
  · simp only [Bool.false_and,Bool.false_eq_true,ite_false]
    apply Matrix.det_eq_zero_of_row_eq_zero 0
    intro n
    simp [coframe,push,indices]
  · cases j
    · simp only [Bool.true_and,Bool.false_eq_true,ite_false]
      apply Matrix.det_eq_zero_of_row_eq_zero 1
      intro n
      simp [coframe,push,indices]
    · simp only [Bool.true_and,ite_true]
      unfold blade jac
      congr 1
      ext a b
      fin_cases a <;> cases h <;> simp [indices,push,coframe,jac,blade]

theorem pullback (coeff : Components) (x y : ℝ) (r : Four) (v : Fin 4→Four) :
    fourForm coeff (embed x y r) (fun n=>push (v n))=
      (coeff true true false+coeff true true true)*jac v := by
  simp [fourForm,Fintype.sum_bool,blade_pullback]; ring

def basisVector (j : Fin 4) : Four := fun i=>if i=j then 1 else 0

theorem jac_basis : jac basisVector=1 := by
  have a : Matrix.of (fun i j=>basisVector j i) = (1 : Matrix (Fin 4) (Fin 4) ℝ) := by
    ext i j; simp [basisVector,Matrix.one_apply]
  rw [jac,a,Matrix.det_one]

def transverse (v : Seven) : Fin 5→ℝ := ![v 0,v 1,v 2,v 3,v 6]

/-- The σ velocity is vertical, killing any alternating four-form in
the five transverse directions pointwise, irrespective of its coefficients. -/
theorem transverse_zero (Y : AlternatingMap ℝ (Fin 5→ℝ) ℝ (Fin 4)) :
    Y (fun j=>transverse (push (basisVector j)))=0 := by
  apply Y.map_coord_zero 2
  funext j; fin_cases j <;> norm_num [transverse,push,basisVector]

def exchangeSign : Four := ![1,1,1,-1]
def glideSign : Four := ![-1,-1,1,1]

theorem parameter_jacobians (v : Fin 4→Four) :
    jac (fun n i=>exchangeSign i*v n i)= -jac v ∧ jac (fun n i=>glideSign i*v n i)=jac v := by
  have d (s : Four) : jac (fun n i=>s i*v n i)=(∏i,s i)*jac v :=
    Matrix.det_mul_column s (Matrix.of fun i j=>v j i)
  simp [d,exchangeSign,glideSign,Fin.prod_univ_succ]

end OM5.BundleFlux
