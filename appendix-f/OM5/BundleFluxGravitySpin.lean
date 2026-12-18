module
public import OM5.BundleFluxGravitySmall
public import Mathlib.LinearAlgebra.CliffordAlgebra.Basic

/-! Endpoint of the spin path for the counter-rotating frame, in the
Euclidean Clifford algebra, using the manuscript's signs for the two glides. -/
@[expose] public noncomputable section
namespace OM5.BundleFluxGravity
open CliffordAlgebra Real
def euclidean : QuadraticForm ℝ Six := QuadraticMap.weightedSumSquares ℝ (fun _:Fin 6=>(1:ℝ))
abbrev Cl := CliffordAlgebra euclidean
def γ (i : Fin 6) : Cl := ι euclidean (δ i)

theorem gamma_square (i : Fin 6) : γ i*γ i=1 := by
  rw [γ,ι_sq_scalar]
  have q : euclidean (δ i)=1 := by
    simp [euclidean,δ,QuadraticMap.weightedSumSquares_apply]
  rw [q,map_one]

theorem gamma_swap (i j : Fin 6) (h : i≠j) : γ i*γ j= -(γ j*γ i) := by
  apply ι_mul_ι_comm_of_isOrtho
  apply QuadraticMap.isOrtho_def.mpr
  simp only [euclidean,QuadraticMap.weightedSumSquares_apply,one_smul,Pi.add_apply,
    ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro k _
  by_cases a : i=k <;> by_cases b : j=k <;> simp_all [δ]

private theorem switch (i j : Fin 6) (h : i≠j) (t : Cl) : γ i*(γ j*t)= -(γ j*(γ i*t)) := by
  rw [←mul_assoc,gamma_swap i j h,neg_mul,mul_assoc]

private theorem contract (i : Fin 6) (t : Cl) : γ i*(γ i*t)=t := by
  rw [←mul_assoc,gamma_square,one_mul]

def liftA : Cl := γ 0*γ 2*γ 4*γ 5
def liftB : Cl := -(γ 1*γ 3*γ 4*γ 5)

theorem glide_spin_product : liftA*liftB= -(γ 0*γ 1*(γ 2*γ 3)) := by
  unfold liftA liftB
  simp only [mul_neg,neg_inj,mul_assoc]
  conv_lhs => rw [show γ 5=γ 5*1 from (mul_one _).symm]
  simp only [mul_assoc,one_mul]
  have n (t : Cl) : γ 5*(γ 1*t)= -(γ 1*(γ 5*t)) := switch 5 1 (by decide) t
  have m (t : Cl) : γ 4*(γ 1*t)= -(γ 1*(γ 4*t)) := switch 4 1 (by decide) t
  have k (t : Cl) : γ 2*(γ 1*t)= -(γ 1*(γ 2*t)) := switch 2 1 (by decide) t
  have l (t : Cl) : γ 5*(γ 3*t)= -(γ 3*(γ 5*t)) := switch 5 3 (by decide) t
  have o (t : Cl) : γ 4*(γ 3*t)= -(γ 3*(γ 4*t)) := switch 4 3 (by decide) t
  simp only [n,m,k,l,o,mul_neg,neg_neg]
  rw [switch 5 4 (by decide)]
  simp only [mul_neg,neg_neg,contract,mul_one,gamma_square]

/-- Two commuting coordinate-plane half-angle factors with opposite signs. -/
def spinPath (s : ℝ) : Cl :=
  (algebraMap ℝ Cl (cos (π*s)) - sin (π*s) • (γ 0*γ 1)) *
  (algebraMap ℝ Cl (cos (π*s)) + sin (π*s) • (γ 2*γ 3))

theorem spin_endpoints : spinPath 0=1 ∧ spinPath (1/2)=liftA*liftB ∧ spinPath 1=1 := by
  rw [glide_spin_product]
  have e : π*(1/2)=π/2 := by ring
  simp only [spinPath,e,mul_zero,cos_zero,sin_zero,cos_pi_div_two,sin_pi_div_two,
    mul_one,cos_pi,sin_pi,zero_smul,sub_zero,add_zero,map_one,map_zero,map_neg,one_smul,
    zero_sub,zero_add,neg_mul,one_mul,neg_neg,and_self]

end OM5.BundleFluxGravity
