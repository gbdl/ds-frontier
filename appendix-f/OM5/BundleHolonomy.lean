module
public import OM5.PhysicalWall
public import Mathlib.LinearAlgebra.UnitaryGroup
public import Mathlib.GroupTheory.QuotientGroup.Basic
public import Mathlib.GroupTheory.Subgroup.Center

/-! The generic flat triple in the actual group SU(3)^3 / diagonal Z₃.
The σ transport is the central matrix in the first factor only. -/
@[expose] public noncomputable section
namespace OM5.BundleHolonomy
open PhysicalWall Matrix
open scoped Matrix ComplexConjugate
abbrev M := Matrix (Fin 3) (Fin 3) ℂ
abbrev SU := specialUnitaryGroup (Fin 3) ℂ

theorem zeta_root : IsPrimitiveRoot zeta 3 := Complex.isPrimitiveRoot_exp 3 (by decide)
theorem unitz : zeta * star zeta=1 := by
  change zeta*conj zeta=1
  rw [Complex.mul_conj',zeta_root.norm'_eq_one (by decide)]; norm_num

theorem diagonal_unit (x y z : ℂ) (a : x*star x=1) (b : y*star y=1) (c : z*star z=1)
    (d : x*y*z=1) : Matrix.diagonal ![x,y,z] ∈ specialUnitaryGroup (Fin 3) ℂ := by
  refine (mem_specialUnitaryGroup_iff).mpr ⟨mem_unitaryGroup_iff.mpr ?_,?_⟩
  · rw [star_eq_conjTranspose,diagonal_conjTranspose,diagonal_mul_diagonal]
    ext i j
    by_cases ij : i=j
    · subst j; fin_cases i <;> simp [diagonal_apply,Function.comp_def] <;> assumption
    · simp [diagonal_apply,ij]
  · simp [det_diagonal,Fin.prod_univ_succ]; linear_combination d

def Z : SU := ⟨Matrix.diagonal ![zeta,zeta,zeta],diagonal_unit _ _ _ unitz unitz unitz (by
  have h:=zeta_root.pow_eq_one; linear_combination h)⟩
def D : SU := ⟨clock,diagonal_unit _ _ _ (by simp) unitz (by
  change zeta^2*(starRingEnd ℂ) (zeta^2)=1
  rw [map_pow,←mul_pow]; change (zeta*star zeta)^2=1; rw [unitz]; norm_num)
  (by have h:=zeta_root.pow_eq_one; linear_combination h)⟩
def S : SU := ⟨cycle,by
  apply mem_specialUnitaryGroup_iff.mpr
  constructor
  · apply mem_unitaryGroup_iff.mpr
    ext i j; fin_cases i <;> fin_cases j <;> simp [cycle,star_eq_conjTranspose,Matrix.mul_apply,Fin.sum_univ_succ,one_apply]
  · simp [cycle,det_fin_three]⟩

theorem Z_scalar : (Z: M)=zeta • 1 := by
  ext i j; by_cases h:i=j
  · subst j; fin_cases i <;> simp [Z,diagonal_apply]
  · simp [Z,diagonal_apply,one_apply,h]

theorem Z_central (g : SU) : Commute Z g := by
  apply Subtype.ext
  change (Z : M)*g.val=g.val*(Z:M)
  simp [Z_scalar,smul_mul,mul_smul_comm]

theorem DS : D*S=Z*(S*D) := by
  apply Subtype.ext
  change clock*cycle=(Z:M)*(cycle*clock)
  rw [Z_scalar,smul_mul,one_mul,clock_shift]

theorem Z_order : Z^3=1 ∧ Z≠1 := by
  constructor
  · apply Subtype.ext
    change (Z:M)^3=1
    simp [Z_scalar,smul_pow,zeta_root.pow_eq_one]
  · intro h
    have e:=congrArg (fun a:SU=>(a:M) 0 0) h
    have ne:=zeta_root.ne_one (by decide : 1<3)
    exact ne (by simpa [Z,diagonal_apply] using e)

abbrev Triple := Fin 3→SU
def diagonalZ : Triple := fun _=>Z
def centralSubgroup := Subgroup.zpowers diagonalZ

instance : centralSubgroup.Normal := Subgroup.normal_of_le_center <| by
  apply Subgroup.zpowers_le.mpr
  apply Subgroup.mem_center_iff.mpr
  intro g; funext i; exact (Z_central (g i)).eq.symm

abbrev H := Triple ⧸ centralSubgroup
def mapH (g : Triple) : H := QuotientGroup.mk' centralSubgroup g
def du : Triple := fun _=>D
def sv : Triple := fun _=>S
def wz : Triple := ![Z,1,1]

theorem diagonal_trivial : mapH diagonalZ=1 :=
  (QuotientGroup.eq_one_iff diagonalZ).mpr (Subgroup.mem_zpowers diagonalZ)

theorem sigma_nontrivial : mapH wz ≠ 1 := by
  intro e
  obtain ⟨k,hk⟩ := (QuotientGroup.eq_one_iff wz).mp e
  have h0:=congrFun hk 0
  have h1:=congrFun hk 1
  change Z^k=Z at h0
  change Z^k=1 at h1
  exact Z_order.2 (h0.symm.trans h1)

theorem commuting_triple :
    Commute (mapH du) (mapH sv) ∧ Commute (mapH du) (mapH wz) ∧ Commute (mapH sv) (mapH wz) := by
  have eq : du*sv=diagonalZ*(sv*du) := funext fun _=>DS
  have toral (g : Triple) : Commute g wz := by
    show g*wz=wz*g
    funext i; change g i*wz i=wz i*g i
    fin_cases i <;> simp [wz,(Z_central _).eq]
  constructor
  · change mapH du * mapH sv = mapH sv * mapH du
    have h:=congrArg (QuotientGroup.mk' centralSubgroup) eq
    simpa only [mapH,map_mul,show QuotientGroup.mk' centralSubgroup diagonalZ=1 from diagonal_trivial,one_mul] using h
  · exact ⟨(toral du).map _,(toral sv).map _⟩

end OM5.BundleHolonomy
