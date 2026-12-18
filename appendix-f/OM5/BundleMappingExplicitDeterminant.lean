module
public import OM5.BundleMappingExplicitRepresentation
public import OM5.BundleMagnetic

/-! Coordinate-dependent equal-determinant lift on the entire smaller
mapping torus. The determinant logarithm and the electric flat line
determine the mixed cocycle by the rank-three Chern polynomial. -/
@[expose] public noncomputable section
namespace OM5.BundleMapping
open Matrix PhysicalWall BundleHolonomy
open scoped ComplexConjugate
open BundleDeterminantLift (circle circle_add circle_int circle_third)

theorem circle_root (n : ℤ) : circle ((n:ℝ)/3)=rootValue (n:Colour) := by
  have h : n=n%3+3*(n/3) := by omega
  have val : ((n:Colour).val:ℤ)=n%3 := ZMod.val_intCast n
  have e : (n:ℝ)/3=((n%3:ℤ):ℝ)/3+(n/3:ℤ) := by
    have eq : (n:ℝ)=((n%3:ℤ):ℝ)+3*(n/3:ℤ) := by exact_mod_cast h
    linarith
  rw [e,circle_add,circle_int,mul_one,rootValue]
  have cases : n%3=0 ∨ n%3=1 ∨ n%3=2 := by omega
  rcases cases with h | h | h
  · rw [h,show (n:Colour).val=0 by omega];simp [circle]
  · rw [h,show (n:Colour).val=1 by omega];simp only [Int.cast_one,pow_one];exact circle_third
  · rw [h,show (n:Colour).val=2 by omega];norm_num only [Int.cast_ofNat]
    rw [show (2/3:ℝ)=1/3+1/3 by ring,circle_add,circle_third,pow_two]

def orbitY (g : Deck) (y : ℝ) : ℝ := g.v+sign g.s*y
def detLog (g : Deck) (y : ℝ) : ℝ := -((g.u*sign g.s:ℤ):ℝ)*y

theorem determinant_defect (g h : Deck) (y : ℝ) :
    detLog g (orbitY h y)+detLog h y-detLog (g*h) y= -(multiplier g h:ℝ) := by
  change _+_-detLog (compose g h) _=_
  simp only [detLog,orbitY,multiplier,compose,sign_add];push_cast
  have sq : (sign g.s:ℝ)*(sign g.s:ℝ)=1 := by rw [←Int.cast_mul,sign_sq,Int.cast_one]
  linear_combination (h.u:ℝ)*(sign h.s:ℝ)*y*sq

/-- Applying the same scalar to all three SU(3) matrices corrects their
projective multiplication when the base coordinate is translated. -/
def determinantWord (g : Deck) (y : ℝ) (i : Fin 3) : M :=
  circle (detLog g y/3) • blockWords g i

theorem determinant_action (g h : Deck) (y : ℝ) (i : Fin 3) :
    determinantWord g (orbitY h y) i*determinantWord h y i=determinantWord (g*h) y i := by
  have e:=congrFun (blocks_mul g h) i
  change blockWords g i*blockWords h i=rootValue (multiplier g h:Colour) • blockWords (g*h) i at e
  unfold determinantWord
  rw [smul_mul,mul_smul_comm,e,smul_smul,smul_smul,←circle_root,←circle_add,←circle_add]
  congr 2;linarith only [determinant_defect g h y]

theorem determinant_equal (g : Deck) (y : ℝ) (i : Fin 3) :
    (determinantWord g y i).det=circle (detLog g y) := by
  have h : (blockWords g i).det=1 := (mem_specialUnitaryGroup_iff.mp (blocks_unitary g i)).2
  simp only [determinantWord,det_smul,Fintype.card_fin,h,mul_one]
  rw [show ∀ z : ℂ,z^3=z*z*z by intro z;ring,←circle_add,←circle_add]
  congr 1;ring

theorem determinant_unitary (g : Deck) (y : ℝ) (i : Fin 3) :
    determinantWord g y i∈unitaryGroup (Fin 3) ℂ := by
  let t:=detLog g y/3
  have z : circle t*star (circle t)=1 := by
    change circle t * conj (circle t)=1
    rw [Complex.mul_conj'];simp [BundleDeterminantLift.circle,Complex.norm_exp]
  have w:=mem_unitaryGroup_iff.mp ((mem_specialUnitaryGroup_iff.mp (blocks_unitary g i)).1)
  apply mem_unitaryGroup_iff.mpr
  change (circle t • blockWords g i)*star (circle t • blockWords g i)=1
  rw [star_smul,smul_mul,mul_smul_comm,w,smul_smul,z,one_smul]

/-- Untwisted first-block word. All three neutral words are conjugate by
the corresponding components of the constant frame. -/
def neutralWord (g : Deck) (y : ℝ) := circle (detLog g y/3) • bareWord g

def electricLog (g : Deck) : ℝ := -(g.s:ℝ)/3

theorem electric_closed (g h : Deck) : cob1 electricLog g h=0 := by
  change -(h.s:ℝ)/3-(-((g.s+h.s:ℤ):ℝ)/3)+(-(g.s:ℝ)/3)=0
  push_cast;ring

theorem determinant_twist (g : Deck) (y : ℝ) :
    determinantWord g y 0=circle (electricLog g) • neutralWord g y ∧
    determinantWord g y 1=fibreShift*neutralWord g y*inverseShift ∧
    determinantWord g y 2=inverseShift*neutralWord g y*fibreShift := by
  have e : circle (electricLog g)*rootValue (g.s:Colour)=1 := by
    rw [←circle_root,←circle_add,electricLog,show -(g.s:ℝ)/3+g.s/3=0 by ring];simp [circle]
  dsimp only [determinantWord,blockWords,neutralWord,Matrix.cons_val_zero,Matrix.cons_val_one,Matrix.cons_val_two,
    Matrix.cons_val_fin_one]
  constructor
  · rw [bareWord,smul_comm (circle (electricLog g)),smul_smul,smul_smul,mul_assoc,e,mul_one]
  · simp [mul_smul_comm,smul_mul]

/-- The degree-four polynomial on equal-determinant bundles changes by
−2 d l −3 l² when one rank-three factor with c₁=d is tensored with l
and the common determinant is retained (l has order three). -/
theorem chern_tensor_difference {R : Type*} [CommRing R] (d l : R) (s c₂ c₃ : R) :
    (d^2-((s+2*d*l+3*l^2)+c₂+c₃))-(d^2-(s+c₂+c₃))= -2*d*l-3*l^2 := by ring

/-- Polarization of the elementary symmetric polynomial in three line roots. -/
theorem rank_three_twist {R : Type*} [CommRing R] (x y z l : R) :
    (x+l)*(y+l)+(x+l)*(z+l)+(y+l)*(z+l)=x*y+x*z+y*z+2*(x+y+z)*l+3*l^2 := by ring

/-- Ordered cup representative of the above difference. Its inputs are
the actual determinant log defect and the actual electric return log.
The universal comparison to the E8 differential character is separate. -/
def determinantChange (g h k : Deck) (y : ℝ) : Turns :=
  ↑(-2*(detLog g (orbitY h y)+detLog h y-detLog (g*h) y)*electricLog k-
    3*electricLog g*cob1 electricLog h k)

theorem determinant_mixed (g h k : Deck) (y : ℝ) : determinantChange g h k y=mixed g h k := by
  unfold determinantChange
  rw [determinant_defect,electric_closed]
  change (↑(-2* -(multiplier g h:ℝ)*(-(k.s:ℝ)/3)-3*electricLog g*0):Turns)=
    ↑(((multiplier g h*k.s:ℤ):ℝ)/3)
  have eq : -2* -(multiplier g h:ℝ)*(-(k.s:ℝ)/3)-3*electricLog g*0=
      ((multiplier g h*k.s:ℤ):ℝ)/3+(-(multiplier g h*k.s):ℤ) := by push_cast;ring
  rw [eq,AddCircle.coe_add];have dz (n : ℤ) : (↑(n:ℝ):Turns)=0 := by simp
  rw [dz,add_zero]

end OM5.BundleMapping
