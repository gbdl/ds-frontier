module
public import OM5.BundleFrameLevelCubic

/-! Exact comparison of the cubic in the normalized Weyl--Fourier
basis with its cubic in permuted ordinary matrix coordinates. -/
@[expose] public noncomputable section
namespace OM5.BundleFrame.Level
open Matrix BundleFrame.Cubic BundleFrame.Weyl BundleCubicWeights PhysicalWall

def unit (p : Index) : Mat I₃ := single p.1.1 p.1.2 1
def standard (p : Index) : Trip := fun i=>if i=p.2 then unit p else 0

theorem traceUnit (p : Index) : (unit p).trace=(oneTrace p:ℂ) := by
  by_cases h : p.1.1=p.1.2 <;> simp [unit,oneTrace,h]

theorem traceTwoUnits (p q : Index) : (unit p*unit q).trace=(twoTrace p q:ℂ) := by
  by_cases h : p.1.2=q.1.1
  · by_cases j : p.1.1=q.1.2 <;> simp [unit,h,j,twoTrace,eq_comm]
  · simp [unit,single_mul_single_of_ne _ _ _ _ h,twoTrace,h]

theorem traceThreeUnits (p q r : Index) : (unit p*unit q*unit r).trace=(threeTrace p q r:ℂ) := by
  by_cases h : p.1.2=q.1.1
  · simp [unit,h,trace_single_mul,threeTrace,single_apply,eq_comm]
  · simp [unit,single_mul_single_of_ne _ _ _ _ h,threeTrace,h]

theorem polar_units (p q r : Index) : polarization (standard p) (standard q) (standard r)=
    (standardCoeff p q r:ℂ) := by
  let T := oneTrace p*oneTrace q*oneTrace r-oneTrace p*twoTrace q r-oneTrace q*twoTrace p r-
    oneTrace r*twoTrace p q+threeTrace p q r+threeTrace p r q
  have d : detPolar (unit p) (unit q) (unit r)=(T:ℂ) := by
    simp [T,detPolar,traceUnit,traceTwoUnits,traceThreeUnits]
  have s (i : I₃) : detPolar (standard p i) (standard q i) (standard r i)=
      if i=p.2 ∧ p.2=q.2 ∧ q.2=r.2 then (T:ℂ) else 0 := by
    by_cases a : i=p.2 <;> by_cases b : i=q.2 <;> by_cases c : i=r.2 <;>
      simp_all [standard,detPolar]
  have t (p q r : Index) : term (standard p) (standard q) (standard r)= (standardTerm p q r:ℂ) := by
    unfold term standard standardTerm
    by_cases a : p.2=0 <;> by_cases b : q.2=1 <;> by_cases c : r.2=2 <;>
      simp [a,b,c,eq_comm,traceThreeUnits]
  simp only [polarization,s,t,standardCoeff,Int.cast_sub,Int.cast_add]
  congr 1
  by_cases h : p.2 = q.2 ∧ q.2 = r.2
  · simp [h.1,h.2,standardDet,T]
  · simp only [h, and_false, ite_false, Finset.sum_const_zero, standardDet, Int.cast_zero]

def changePhase (p : Index) : ℂ := ev (inversePhase (sixth p))
theorem units (i : Fin 6) : ‖ev (inversePhase i)‖=1 := by
  have z := BundleHolonomy.zeta_root.norm'_eq_one (by decide)
  have e := BundleHolonomy.zeta_root.geom_sum_eq_zero (by decide)
  rw [Finset.sum_range_succ,Finset.sum_range_succ,Finset.sum_range_one] at e
  have h : (1:ℂ)+zeta= -(zeta^2) := by linear_combination e
  fin_cases i <;> simp [inversePhase,ev,h,z,show -(1:ℂ)+ -zeta=zeta^2 by linear_combination -e]

theorem multiply_phases (i j : Fin 6) : ev (inversePhase (i+j))=ev (inversePhase i)*ev (inversePhase j) := by
  have e := BundleHolonomy.zeta_root.geom_sum_eq_zero (by decide)
  rw [Finset.sum_range_succ,Finset.sum_range_succ,Finset.sum_range_one] at e
  fin_cases i <;> fin_cases j <;> norm_num [Fin.reduceAdd,inversePhase,ev,Fin.reduceOfNat] <;>
    solve | ring | linear_combination e | linear_combination -e

/-- In the E/3 basis the cubic coefficient acquires precisely the
three unit phases of the ordinary matrix entries under the permutation. -/
theorem coefficient_identity (p q r : Index) :
    polarization (E p) (E q) (E r) =
       27*(changePhase p*changePhase q*changePhase r)*
         polarization (standard (permute p)) (standard (permute q)) (standard (permute r)) := by
  rw [Exceptional.coefficient,←ev_coeff,monomial_equality p q r,ev_scale,polar_units,
    multiply_phases,multiply_phases]
  simp [changePhase];ring

def ordinary (v : Index→ℂ) : Trip := ∑p,(changePhase p*v p) • standard (permute p)

theorem change_of_basis (v : Index→ℂ) : invariant (synth (fun p=>v p/3))=invariant (ordinary v) := by
  apply mul_left_cancel₀ (by norm_num : (6:ℂ)≠0)
  rw [cubic_expansion,←diagonal_value,←polarMap_apply]
  simp only [ordinary,map_sum,map_smul,LinearMap.sum_apply,LinearMap.smul_apply,Finset.smul_sum,
    smul_eq_mul,polarMap_apply,Finset.mul_sum]
  apply Finset.sum_congr rfl;intro p _;apply Finset.sum_congr rfl;intro q _;apply Finset.sum_congr rfl;intro r _
  rw [coefficient_identity,reverse_polar (standard (permute r)) (standard (permute q)) (standard (permute p))]
  ring

end OM5.BundleFrame.Level
