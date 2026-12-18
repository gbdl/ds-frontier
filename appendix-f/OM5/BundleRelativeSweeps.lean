module
public import OM5.BundleRelativeChains
public import OM5.BundleRelativeVolume

/-! Pair the descended integral cochain on explicit affine triangulations
of both sweeps. Choosing cut-free end vertices translates the origin of
the periodic u,v,σ coordinates. The normal orientation is u,v,σ,z. -/
@[expose] public noncomputable section
namespace OM5.BundleRelative
open ModeInventory BundleFlux Convexity

def affineSimplex {n : ℕ} (w : Vertices n) : Simplex n where
  toFun t := ∑i,t.weights i • w i
  continuous_toFun := by fun_prop

theorem affine_vertices {n : ℕ} (w : Vertices n) : vertices (affineSimplex w)=w := by
  funext i
  simp [vertices,affineSimplex,StdSimplex.single,Finsupp.single_apply,ite_smul,Finset.sum_ite_eq']

def lowerEnd : Four := ![-1/8,-1/8,-1/8,0]
def upperEnd (small : Bool) : Four := ![7/8,7/8,if small then 3/8 else 7/8,1/4]
def corner (small : Bool) (x y : ℝ) (d : Fin 4→Bool) : Seven :=
  embed x y (fun i=>if d i then upperEnd small i else lowerEnd i)

def bottomCount (l : Label) (i : Fin 4) : ℤ := if i=3 ∧ l.2.2 then 0 else -1
def crossings (small : Bool) (l : Label) : Fin 4→ℤ :=
  ![1,1,if small && l.1 then 0 else 1,if l.2.1 || l.2.2 then 0 else 1]

theorem corner_height (small : Bool) (l : Label) (x y : ℝ) (d : Fin 4→Bool) (i : Fin 4) :
    height l i (corner small x y d)=bottomCount l i+(if d i then crossings small l i else 0) := by
  apply lift_open
  all_goals have D : displacement l i (corner small x y d)=
      (if d i then upperEnd small i else lowerEnd i)-cuts l i := by fin_cases i <;> rfl
  all_goals rw [D]
  all_goals rcases l with ⟨a,b,c⟩; cases hd : d i <;> cases small <;> cases a <;> cases b <;> cases c <;> fin_cases i <;>
    norm_num [bottomCount,crossings,cuts,upperEnd,lowerEnd]

def simplexVertices (small : Bool) (x y : ℝ) (π : Equiv.Perm (Fin 4)) : Vertices 4 :=
  fun j=>corner small x y (fun i=>decide ((π.symm i).val<j.val))

theorem simplex_edge (small : Bool) (l : Label) (x y : ℝ) (π : Equiv.Perm (Fin 4)) (i : Fin 4) :
    edge l i (simplexVertices small x y π i.castSucc) (simplexVertices small x y π i.succ)=
    (if π.symm i=i then crossings small l i else 0) := by
  simp only [edge,simplexVertices,corner_height,Fin.val_castSucc,Fin.val_succ,decide_eq_true_eq]
  by_cases h : π.symm i=i
  · simp [h]
  · have ne : (π.symm i).val≠i.val := fun e=>h (Fin.ext e)
    rcases lt_or_gt_of_ne h with e|e
    · simp [h,e,e.le]
    · simp [h,not_lt_of_gt e,not_le_of_gt e]

theorem simplex_product (small : Bool) (l : Label) (x y : ℝ) (π : Equiv.Perm (Fin 4)) :
    product l (simplexVertices small x y π)=if π=1 then ∏i,crossings small l i else 0 := by
  have h : product l (simplexVertices small x y π)=
       ∏i,if π.symm i=i then crossings small l i else 0 := by
    rw [← Finset.prod_congr rfl (fun i _=>simplex_edge small l x y π i)]
    simp [product,Fin.prod_univ_succ,mul_assoc]
  rw [h]
  split
  · rename_i eq;subst π; rfl
  · rename_i ne
    have someIndex : ∃i,π.symm i≠i := by
      by_contra! e
      apply ne
      apply Equiv.ext; intro i
      exact (π.apply_symm_apply i).symm.trans (congrArg π (e i)) |>.symm
    obtain ⟨i,hi⟩:=someIndex
    exact Finset.prod_eq_zero (Finset.mem_univ i) (if_neg hi)

def sweepChain (small : Bool) (x y : ℝ) : Chains 4 :=
  ∑π : Equiv.Perm (Fin 4),(Equiv.Perm.sign π:ℤ) • cell (affineSimplex (simplexVertices small x y π))

theorem sweep_evaluation (small : Bool) (x y : ℝ) :
    integralPeriod (QuotientAddGroup.mk (sweepChain small x y))=if small then 1 else 2 := by
  change liftEvaluation (sweepChain small x y)=_
  simp only [sweepChain,map_sum,map_zsmul,liftEvaluation,FreeAbelianGroup.lift_apply_of,
    affine_vertices,integerClass,simplex_product]
  simp [Finset.sum_ite_irrel]
  cases small <;> decide

theorem sweep_measurements (p c : ℝ) (other : Components) (Y : TransverseField) :
    (integralPeriod (QuotientAddGroup.mk (sweepChain false 0 0)):ℝ)=
      genericIntegral (density c (p+8) other Y 0 0)-genericIntegral (density c p other Y 0 0) ∧
    (integralPeriod (QuotientAddGroup.mk (sweepChain true (1/4) (1/4))):ℝ)=
      smallIntegral (density c (p+8) other Y (1/4) (1/4))-smallIntegral (density c p other Y (1/4) (1/4)) := by
  rw [sweep_evaluation,sweep_evaluation,(eight_step c p other Y).1,(eight_step c p other Y).2]
  norm_num

end OM5.BundleRelative
