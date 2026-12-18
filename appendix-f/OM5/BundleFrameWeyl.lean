module
public import OM5.BundleFrameTorus
public import OM5.BundleHolonomy
public import Mathlib.LinearAlgebra.Matrix.Kronecker

/-! Joint clock--shift eigenbasis on the nine-dimensional block of matrices
with the action X ↦ g₁ X g₂⁻¹. Diagonal scalar pairs act trivially. -/
@[expose] public noncomputable section
namespace OM5.BundleFrame.Weyl
open Matrix BundleProjector PhysicalWall
open scoped Matrix Kronecker
set_option backward.isDefEq.respectTransparency false

abbrev I₃ := Fin 3
abbrev I₉ := I₃×I₃
def χ (a : I₃) : ℂ := ![1,zeta,zeta^2] a

theorem character_add (a b : I₃) : χ (a+b)=χ a*χ b := by
  have h := BundleHolonomy.zeta_root.pow_eq_one
  have q : zeta^4=zeta := by rw [pow_succ,h,one_mul]
  fin_cases a <;> fin_cases b <;> norm_num [χ,Fin.reduceOfNat] <;> ring_nf <;> simp [h,q]

theorem character_sum (a : I₃) : (∑j : I₃,χ (a*j))=if a=0 then 3 else 0 := by
  have h := BundleHolonomy.zeta_root.geom_sum_eq_zero (by decide)
  rw [Finset.sum_range_succ,Finset.sum_range_succ,Finset.sum_range_one] at h
  fin_cases a <;> norm_num [Fin.sum_univ_succ,χ] at * <;> linear_combination h

def basis : Mat I₉ := fun i j=> if i.1-i.2=j.1 then χ (j.2*i.2) else 0
def dual : Mat I₉ := fun j i=> if i.1-i.2=j.1 then χ (-j.2*i.2)/3 else 0

theorem basis_inverse : (dual : Mat I₉)*basis=1 ∧ (basis : Mat I₉)*dual=1 := by
  suffices h : (dual : Mat I₉)*basis=1 from ⟨h,mul_eq_one_comm.mp h⟩
  ext ⟨a,b⟩ ⟨c,d⟩
  rw [Matrix.mul_apply,Fintype.sum_prod_type,Finset.sum_comm]
  by_cases e : a=c
  · subst c
    have row (j : I₃) :
        (∑i : I₃,dual (a,b) (i,j)*basis (i,j) (a,d))=χ ((d-b)*j)/3 := by
      simp only [dual,basis,sub_eq_iff_eq_add,ite_mul,zero_mul,mul_ite,mul_zero,ite_self,
        Finset.sum_ite_eq',Finset.mem_univ,if_true]
      rw [div_mul_eq_mul_div,←character_add];rw [sub_mul,neg_mul,sub_eq_add_neg,add_comm]
    simp_rw [row];rw [←Finset.sum_div,character_sum]
    by_cases h : d=b
    · subst d;simp
    · simp [h,sub_eq_zero,Matrix.one_apply,Ne.symm h]
  · have zero (i j : I₃) : dual (a,b) (i,j)*basis (i,j) (c,d)=0 := by
      by_cases v : i-j=a
      · simp [dual,basis,v,e]
      · simp [dual,v]
    simp_rw [zero,Finset.sum_const_zero];simp [Matrix.one_apply,e]

def clockBlock : Mat I₉ := clock ⊗ₖ clock.map star
def shiftBlock : Mat I₉ := cycle ⊗ₖ cycle
def clockDiagonal : Mat I₉ := diagonal fun k=>χ k.1
def shiftDiagonal : Mat I₉ := diagonal fun k=>χ (-k.2)

theorem clock_block : clockBlock=diagonal (fun k=>χ (k.1-k.2)) := by
  have h : ∀a : I₃,star (χ a)=χ (-a) := by
    intro a
    have root := BundleHolonomy.zeta_root.pow_eq_one
    have zk := BundleHolonomy.unitz
    have sc : star zeta=zeta^2 := by calc
      _=zeta^3*star zeta := by rw [root,one_mul]
      _=zeta^2*(zeta*star zeta) := by ring
      _=_ := by rw [zk,mul_one]
    fin_cases a <;> norm_num [χ,sc,star_pow] <;> linear_combination zeta*root
  change (diagonal χ ⊗ₖ (diagonal χ).map star)=_
  rw [Matrix.diagonal_map (by simp),diagonal_kronecker_diagonal]
  congr 1;funext k;rw [sub_eq_add_neg,character_add,h]

theorem shift_block (i j : I₉) : shiftBlock i j =
    if i=(j.1+1,j.2+1) then 1 else 0 := by
  rcases i with ⟨a,b⟩;rcases j with ⟨c,d⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases d <;>
    norm_num [shiftBlock,cycle,Matrix.kroneckerMap_apply,Prod.ext_iff]

theorem joint_eigenbasis :
    clockBlock*basis=basis*clockDiagonal ∧ shiftBlock*basis=basis*shiftDiagonal := by
  constructor
  · rw [clock_block]
    ext ⟨a,b⟩ ⟨c,d⟩
    rw [Matrix.diagonal_mul,clockDiagonal,Matrix.mul_diagonal]
    by_cases h : a-b=c <;> simp [basis,h,mul_comm]
  · ext ⟨a,b⟩ ⟨c,d⟩
    rw [shiftDiagonal,Matrix.mul_diagonal,Matrix.mul_apply,Fintype.sum_prod_type]
    have step (x y : I₃) : shiftBlock (a,b) (x,y)=if x=a-1 ∧ y=b-1 then 1 else 0 := by
      rw [shift_block];simp only [Prod.mk.injEq];congr 1;apply propext;constructor <;> rintro ⟨h,k⟩ <;> constructor <;> grind
    simp_rw [step,ite_mul,one_mul,zero_mul]
    simp only [ite_and,Finset.sum_ite_eq',Finset.mem_univ,if_true,Finset.sum_ite_irrel,Finset.sum_const_zero]
    have eq : a-1-(b-1)=a-b := by abel
    by_cases h : a-b=c
    · simp [basis,eq,h,mul_sub]
      rw [sub_eq_add_neg,character_add]
    · simp [basis,eq,h]

end OM5.BundleFrame.Weyl
