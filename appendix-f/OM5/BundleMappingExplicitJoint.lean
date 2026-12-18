module
public import OM5.BundleMappingExplicitMatrices
public import OM5.BundleLevel

/-! The joint central reallocation in the four SU(3) blocks.
On the fixed slice, the original magnetic u holonomy is ζ times the
sign lift; its two other E6 factors absorb the compensating phases.
The E6 blocks are in the common J-conjugated returning basis, so the
u and v returns become the clock and shift. The explicit semilinear
glide calculation in BundleMappingExplicitGlides fixes this basis. -/
@[expose] public noncomputable section
namespace OM5.BundleMapping
open PhysicalWall BundleHolonomy Matrix
open scoped Matrix

abbrev fibreShift := PhysicalWall.cycle
abbrev inverseShift := PhysicalWall.cycle^2

theorem shift_data :
    fibreShift^3=1 ∧ fibreShift*clock*inverseShift=zeta^2 • clock ∧ inverseShift*clock*fibreShift=zeta • clock ∧
    fibreShift*reflection*inverseShift=inverseShift*reflection ∧ inverseShift*reflection*fibreShift=fibreShift*reflection := by
  have r := zeta_root.pow_eq_one
  refine ⟨?_,?_,?_,?_,?_⟩ <;> ext i j <;> fin_cases i <;> fin_cases j <;>
    norm_num [fibreShift,inverseShift,PhysicalWall.cycle,reflection,clock,pow_succ,Matrix.mul_apply,Matrix.vecMul,dotProduct,Matrix.diagonal_apply,Fin.sum_univ_succ,Matrix.one_apply] <;>
    first | linear_combination r | linear_combination -r | linear_combination -zeta*r | linear_combination zeta*r

theorem roots_zero : rootValue 0=1 := by change zeta^0=1;simp
theorem roots_one : rootValue 1=zeta := by change zeta^1=zeta;simp
theorem roots_two : rootValue 2=zeta^2 := rfl

def bareWord (g : Deck) := rootValue (g.s:Colour) • wordMatrix g

def blockWords (g : Deck) : Fin 3→M :=
  ![wordMatrix g,fibreShift*bareWord g*inverseShift,inverseShift*bareWord g*fibreShift]

private theorem commute_sh : fibreShift*inverseShift=1 ∧ inverseShift*fibreShift=1 := by
  have a:=shift_data.1
  constructor
  · change fibreShift*fibreShift^2=1;rw [←pow_succ',a]
  · change fibreShift^2*fibreShift=1;rw [←pow_succ,a]

private theorem bare_mul (g h : Deck) :
    bareWord g*bareWord h=rootValue (multiplier g h:Colour) • bareWord (g*h) := by
  change (rootValue _ • wordMatrix g)*(rootValue _ • wordMatrix h)=_ • (rootValue (↑(g.s+h.s):Colour) • wordMatrix _)
  rw [smul_mul,mul_smul_comm,word_mul,Int.cast_add,root_add]
  simp only [smul_smul];congr 1;ring

theorem blocks_mul (g h : Deck) :
    blockWords g*blockWords h=rootValue (multiplier g h:Colour) • blockWords (g*h) := by
  funext i
  change blockWords g i*blockWords h i=rootValue (multiplier g h:Colour) • blockWords (g*h) i
  fin_cases i
  · exact word_mul g h
  · change (fibreShift*bareWord g*inverseShift)*(fibreShift*bareWord h*inverseShift)= rootValue (multiplier g h:Colour) • (fibreShift*bareWord (g*h)*inverseShift)
    rw [show (fibreShift*bareWord g*inverseShift)*(fibreShift*bareWord h*inverseShift) =
      fibreShift*(bareWord g*(inverseShift*fibreShift)*bareWord h)*inverseShift by simp [mul_assoc],commute_sh.2,mul_one,bare_mul,mul_smul_comm,smul_mul]
  · change (inverseShift*bareWord g*fibreShift)*(inverseShift*bareWord h*fibreShift)= rootValue (multiplier g h:Colour) • (inverseShift*bareWord (g*h)*fibreShift)
    rw [show (inverseShift*bareWord g*fibreShift)*(inverseShift*bareWord h*fibreShift) =
      inverseShift*(bareWord g*(fibreShift*inverseShift)*bareWord h)*fibreShift by simp [mul_assoc],commute_sh.1,mul_one,bare_mul,mul_smul_comm,smul_mul]

theorem blocks_generators :
    blockWords ⟨1,0,0⟩= ![clock,zeta^2 • clock,zeta • clock] ∧
    blockWords ⟨0,1,0⟩= ![fibreShift,fibreShift,fibreShift] ∧
    blockWords ⟨0,0,1⟩= ![zeta^2 • reflection,inverseShift*reflection,fibreShift*reflection] ∧
    blockWords ⟨0,0,2⟩= ![(Z:M),1,1] := by
  have r : zeta*zeta^2=1 := by linear_combination zeta_root.pow_eq_one
  have b₀ (u v : ℤ) : bareWord ⟨u,v,0⟩=wordMatrix ⟨u,v,0⟩ := by simp [bareWord,roots_zero]
  have b₁ : bareWord ⟨0,0,1⟩=reflection := by
    change rootValue 1 • wordMatrix ⟨0,0,1⟩=reflection
    rw [roots_one,word_faces.2.2.1,smul_smul,r,one_smul]
  have b₂ : bareWord ⟨0,0,2⟩=1 := by
    change rootValue 2 • wordMatrix ⟨0,0,2⟩=1
    rw [roots_two,word_faces.2.2.2,Z_scalar,smul_smul,mul_comm,r,one_smul]
  have sc : fibreShift*fibreShift*inverseShift=fibreShift := by rw [mul_assoc,commute_sh.1,mul_one]
  have sc' : inverseShift*fibreShift*fibreShift=fibreShift := by rw [commute_sh.2,one_mul]
  simp [blockWords,b₀,b₁,b₂,word_faces.1,word_faces.2.1,word_faces.2.2.1,word_faces.2.2.2,
    shift_data.2.1,shift_data.2.2.1,shift_data.2.2.2.1,shift_data.2.2.2.2,sc,sc',commute_sh.1,commute_sh.2]

/-- Multiplying the adjusted four matrices by the joint kernel element
recovers the literal magnetic transport and the three clock faces. -/
theorem joint_u_shift :
    BundleLevel.inLattice (BundleLevel.centerLift ![1,0,1,2]) ∧
    (fun i : Fin 4=>(![zeta,1,zeta,zeta^2] i : ℂ) •
      (![Matrix.diagonal (![-1,1,-1] : Fin 3→ℂ),blockWords forwardU 0,
          blockWords forwardU 1,blockWords forwardU 2] i : M)) = ![magneticU,clock,clock,clock] := by
  constructor
  · rw [BundleLevel.central_kernel];decide
  · have r : zeta*zeta^2=1 := by linear_combination zeta_root.pow_eq_one
    have b : blockWords forwardU =_ := blocks_generators.1
    funext i;fin_cases i <;> simp [b,magnetic_u_uncubed,smul_smul,r,mul_comm (zeta^2) zeta]

theorem block_factor (g : Deck) : blockWords (tripleU g)=blockWords (kleinProjection g) := by
  have e : wordMatrix (tripleU g)=wordMatrix (kleinProjection g) := by
    ext i j
    change (if i=asIndex (↑g.v+↑(sign g.s)*asColour j)
      then (sign g.s:ℂ)*rootValue ((↑(3*g.u:ℤ):Colour)*↑(sign g.s)*asColour j-↑g.s) else 0)=
      (if i=asIndex (↑g.v+↑(sign g.s)*asColour j)
      then (sign g.s:ℂ)*rootValue (↑(0:ℤ)*↑(sign g.s)*asColour j-↑g.s) else 0)
    rw [Int.cast_mul,show ((3:ℤ):Colour)=0 by decide];simp
  unfold blockWords bareWord
  rw [e];rfl

private theorem word_id : wordMatrix 1=1 := by
  ext i j
  change wordMatrix ⟨0,0,0⟩ i j=(1:M) i j
  fin_cases i <;> fin_cases j <;> dsimp only [wordMatrix,position,centralExponent,sign,asIndex,asColour,rootValue,Matrix.one_apply] <;>
    norm_num (config := {decide := true}) <;> change zeta^0=1 <;> rw [pow_zero]

theorem block_identity : blockWords 1=1 := by
  have b : bareWord 1=1 := by change rootValue 0 • wordMatrix 1=1; rw [roots_zero,word_id,one_smul]
  funext i;fin_cases i <;> simp [blockWords,b,word_id,commute_sh.1,commute_sh.2]

/-- On the triple cover the central multiplier vanishes for every pair
and all three concrete lifts are honest matrix holonomies. -/
def coveredBlocks : Deck→* (Fin 3→M) where
  toFun g := blockWords (tripleU g)
  map_one' := by rw [map_one,block_identity]
  map_mul' g h := by
    rw [map_mul,blocks_mul]
    have r : (multiplier (tripleU g) (tripleU h):Colour)=0 := by
      change ((3*g.u*sign g.s*h.v:ℤ):Colour)=0
      push_cast;rw [show (3:Colour)=0 by decide];simp
    rw [r,roots_zero,one_smul]

theorem covered_period {A : Type*} [AddCommGroup A] (F : (Fin 3→M)→(Fin 3→M)→(Fin 3→M)→A)
    (norm : normalized F) : chain (fun g h k=> F (coveredBlocks g) (coveredBlocks h) (coveredBlocks k))=0 := by
  have xx : coveredBlocks x=1 := by
    change blockWords (tripleU x)=1
    rw [block_factor,show kleinProjection x=1 from rfl,block_identity]
  simp [chain,xx,norm.1,norm.2.1,norm.2.2]

/-- If a differential-character representative splits on the actual
threefold-cover holonomies up to a coboundary, its special period follows
from the generic period. No period on the threefold cover is an input. -/
theorem period_from_covered_blocks (C : Deck→Deck→Deck→Turns)
    (closed : ∀g h k l,cob3 C g h k l=0) (norm : normalized C)
    (F : (Fin 3→M)→(Fin 3→M)→(Fin 3→M)→Turns) (fnorm : normalized F)
    (j : ℤ) (t : Fin 3→ℝ) (D : Deck→Deck→Turns)
    (pull : ∀g h k, C (tripleU g) (tripleU h) (tripleU k)=flatLines j t g h k+
        F (coveredBlocks g) (coveredBlocks h) (coveredBlocks k)+d2 D g h k) :
    chain C=↑((j:ℝ)/2)-torusCycle C := by
  have expand : chain (fun g h k=>C (tripleU g) (tripleU h) (tripleU k))=
      chain (flatLines j t)+chain (fun g h k=>F (coveredBlocks g) (coveredBlocks h) (coveredBlocks k))+chain (d2 D) := by
    unfold chain;simp_rw [pull];abel
  rw [covered_period F fnorm,cycle,add_zero,add_zero,flatLines_period,triple_degree C closed norm] at expand
  rw [←expand,double_degree C closed norm];abel

end OM5.BundleMapping
