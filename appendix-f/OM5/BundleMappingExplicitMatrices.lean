module
public import OM5.BundleMappingExplicit
public import OM5.BundleHolonomy

/-! Clock, shift and the returning AB glide in the first SU(3) factor.
The matrices are in normal order, with the inverse AB fibre identification
for the returning mapping-circle generator. The signed base magnetic
lift is related to the uncubed physical transport by the joint center.
This determines a group-cocycle model, without asserting that these
cochain formulas define the universal differential E8 class. -/
@[expose] public noncomputable section
namespace OM5.BundleMapping
open PhysicalWall BundleHolonomy Matrix
open scoped Matrix ComplexConjugate

abbrev Colour := ZMod 3

def asColour (i : Fin 3) : Colour := i
def asIndex (c : Colour) : Fin 3 := c

def rootValue (p : Colour) : ℂ := zeta^p.val

theorem root_add (p q : Colour) : rootValue (p+q)=rootValue p*rootValue q := by
  have r := zeta_root.pow_eq_one
  fin_cases p <;> fin_cases q
  · change zeta^0=zeta^0*zeta^0;ring
  · change zeta^1=zeta^0*zeta^1;ring
  · change zeta^2=zeta^0*zeta^2;ring
  · change zeta^1=zeta^1*zeta^0;ring
  · change zeta^2=zeta^1*zeta^1;ring
  · change zeta^0=zeta^1*zeta^2;linear_combination -r
  · change zeta^2=zeta^2*zeta^0;ring
  · change zeta^0=zeta^2*zeta^1;linear_combination -r
  · change zeta^1=zeta^2*zeta^2;linear_combination -zeta*r
def position (g : Deck) (i : Colour) : Colour := g.v+(sign g.s:Colour)*i

/-- In S^v D^u J^s order. The returning first-block glide is ζ⁻¹J,
which contributes the last summand. -/
def centralExponent (g : Deck) (i : Colour) : Colour := (g.u:Colour)*(sign g.s:Colour)*i-g.s

def wordMatrix (g : Deck) : M := fun i j=>
  if i=asIndex (position g (asColour j)) then (sign g.s:ℂ)*rootValue (centralExponent g (asColour j)) else 0

theorem position_mul (g h : Deck) (j : Colour) :
    position g (position h j)=position (g*h) j := by
  change _=position (compose g h) j
  simp only [position,compose,sign_add];push_cast;ring

theorem exponent_mul (g h : Deck) (j : Colour) :
    centralExponent g (position h j)+centralExponent h j=
    (multiplier g h:Colour)+centralExponent (g*h) j := by
  have sq : (sign g.s:Colour)*(sign g.s:Colour)=1 := by rw [←Int.cast_mul,sign_sq];rfl
  change _=(multiplier g h:Colour)+centralExponent (compose g h) j
  simp only [centralExponent,position,compose,sign_add,multiplier];push_cast
  linear_combination -((h.u:Colour)*(sign h.s:Colour)*j)*sq

/-- The word multiplication multiplier verified directly on the matrix
entries of the three-dimensional projective representation. -/
theorem word_mul (g h : Deck) :
    wordMatrix g*wordMatrix h=rootValue (multiplier g h:Colour) • wordMatrix (g*h) := by
  ext i j
  rw [Matrix.mul_apply,Finset.sum_eq_single (asIndex (position h (asColour j)))]
  · change wordMatrix g i (asIndex (position h (asColour j)))*wordMatrix h (asIndex (position h (asColour j))) j= _ * wordMatrix (g*h) i j
    simp only [wordMatrix,if_pos rfl,show ∀ i, asColour (asIndex i)=i from fun _=>rfl,position_mul]
    split
    · change _= _ * ((sign (g.s+h.s):ℂ)*_)
      rw [sign_add,Int.cast_mul]
      calc
        _= ((sign g.s:ℂ)*(sign h.s:ℂ))*rootValue (centralExponent g (position h (asColour j))+centralExponent h (asColour j)) := by rw [root_add];simp only [ite_true];ring
        _= _ := by rw [exponent_mul,root_add];ring
    · simp
  · intro i _ neq
    simp [wordMatrix,neq]
  · simp

def reflection : M := !![-1,0,0;0,0,-1;0,-1,0]

theorem word_faces :
    wordMatrix ⟨1,0,0⟩=clock ∧ wordMatrix ⟨0,1,0⟩=PhysicalWall.cycle ∧
    wordMatrix ⟨0,0,1⟩=(zeta^2) • reflection ∧ wordMatrix ⟨0,0,2⟩=(Z:M) := by
  refine ⟨?_,?_,?_,?_⟩ <;> ext i j <;> fin_cases i <;> fin_cases j <;>
    dsimp only [wordMatrix,position,centralExponent,sign,asIndex,asColour,rootValue,clock,PhysicalWall.cycle,reflection,Z,Matrix.diagonal_apply] <;> norm_num (config := {decide := true}) <;>
      first | rfl | (change zeta^0=1;rw [pow_zero]) | (change zeta^1=zeta;rw [pow_one])

/-- First-factor semilinear transition data. A acts by ζ times complex
conjugation and B by the real matrix J times complex conjugation.
Composing A after B gives ζ J; fibre comparison uses its inverse. -/
theorem first_glide_return :
    (zeta • reflection) * wordMatrix ⟨0,0,1⟩=1 ∧
    wordMatrix ⟨0,0,1⟩ * (zeta • reflection)=1 := by
  have jj : reflection*reflection=1 := by
    ext i j;fin_cases i <;> fin_cases j <;> norm_num [reflection,Matrix.mul_apply,Fin.sum_univ_succ,Matrix.one_apply]
  have zz : zeta*zeta^2=1 := by linear_combination zeta_root.pow_eq_one
  rw [word_faces.2.2.1]
  simp [smul_mul,mul_smul_comm,smul_smul,jj,zz,mul_comm (zeta^2) zeta]

theorem magnetic_u_uncubed :
    magneticU=zeta • Matrix.diagonal (![-1,1,-1] : Fin 3→ℂ) := by
  have high : Complex.exp (Real.pi/2*Complex.I*((1/3:ℝ):ℂ))=zeta* -Complex.I := by
    rw [show -Complex.I=Complex.exp (-(Real.pi/2)*Complex.I) by convert Complex.exp_neg_pi_div_two_mul_I.symm using 2 <;> ring]
    unfold zeta;rw [←Complex.exp_add];congr 1;push_cast;ring
  have low : Complex.exp (Real.pi/2*Complex.I*((-2/3:ℝ):ℂ))=zeta* -1 := by
    rw [←Complex.exp_neg_pi_mul_I];unfold zeta;rw [←Complex.exp_add];congr 1;push_cast;ring
  ext i j
  by_cases ij:i=j
  · subst j;fin_cases i
    · change Complex.I⁻¹*Complex.exp (Real.pi/2*Complex.I*((1/3:ℝ):ℂ))=zeta*(-1)
      rw [high,Complex.inv_I];linear_combination zeta*Complex.I_sq
    · change (-Complex.I)⁻¹*Complex.exp (Real.pi/2*Complex.I*((1/3:ℝ):ℂ))=zeta*1
      rw [high,inv_neg,Complex.inv_I];linear_combination -zeta*Complex.I_sq
    · change (1:ℂ)⁻¹*Complex.exp (Real.pi/2*Complex.I*((-2/3:ℝ):ℂ))=zeta*(-1)
      rw [low];simp
  · simp [magneticU,Matrix.diagonal_apply,ij]

end OM5.BundleMapping
