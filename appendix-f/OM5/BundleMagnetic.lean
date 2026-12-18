module
public import OM5.BundleDeterminantLift
public import OM5.BundleMappingHolonomy

/-! The magnetic holonomies on the generic torus have an explicit
single-valued constant traceless diagonal logarithm. -/
@[expose] public noncomputable section
namespace OM5.BundleMagnetic
open Matrix PhysicalWall BundleDeterminantLift BundleHolonomy

def logU (x : ℝ) : Fin 3→ℝ := ![x/3-1/4,x/3+1/4,-2*x/3]
def logV : Fin 3→ℝ := ![1/2,-1/2,0]
def logAt (x : ℝ) : Fin 3→Fin 3→ℝ := ![logU x,logV,logV]
def A (x : ℝ) (j : Fin 3) : M := diagonal fun i=>((2*Real.pi*logAt x j i:ℝ):ℂ)

theorem circle_neg (x : ℝ) : circle (-x)=(circle x)⁻¹ := by
  unfold circle;rw [←Complex.exp_neg]; congr 1;push_cast;ring
theorem quarter : circle (1/4)=Complex.I := by
  unfold circle;convert Complex.exp_pi_div_two_mul_I using 2 <;> push_cast <;> ring
theorem half : circle (1/2)= -1 := by
  unfold circle;convert Complex.exp_pi_mul_I using 2 <;>push_cast <;> ring

theorem holonomies (x : ℝ) :
    (∀i,circle (logU x i)=(BundleMapping.ku i)⁻¹*circle (x*cocharge i)) ∧
    (∀i,circle (logV i)=BundleMapping.kv true i) ∧
    (∀j,(A x j).trace=0) := by
  have negq : circle (-(1/4:ℝ))= -Complex.I := by rw [circle_neg,quarter,Complex.inv_I]
  have negh : circle (-(1/2:ℝ))= -1 := by rw [circle_neg,half];norm_num
  constructor
  · intro i;fin_cases i
    · change circle (x/3-1/4)=Complex.I⁻¹*circle (x*(1/3))
      rw [sub_eq_add_neg,circle_add,negq,Complex.inv_I,show x*(1/3)=x/3 by ring,mul_comm]
    · change circle (x/3+1/4)=(-Complex.I)⁻¹*circle (x*(1/3))
      rw [circle_add,quarter,inv_neg,Complex.inv_I,neg_neg,show x*(1/3)=x/3 by ring,mul_comm]
    · change circle (-2*x/3)=(1:ℂ)⁻¹*circle (x*(-2/3))
      rw [inv_one,one_mul,show -2*x/3=x*(-2/3) by ring]
  constructor
  · intro i;fin_cases i
    · exact half
    · change circle (-1/2)= -1
      simpa only [neg_div] using negh
    · change circle 0=1
      simp [circle]
  · intro j;fin_cases j <;> simp [A,logAt,logU,logV,trace,Fin.sum_univ_succ];all_goals ring

theorem flat_matrix (x : ℝ) (i j : Fin 3) : Commute (A x i) (A x j) := by
  show _*_= _*_
  simp [A,diagonal_mul_diagonal,mul_comm]

theorem periodic_density (x : ℝ) :
    let d (i j : Fin 3) : M := (fun a b : Fin 3=>deriv (fun _:ℝ=>A x j a b) (i:ℝ))
    let t (i j k : Fin 3) := ((A x i)*(d j k-d k j-
      (2*Complex.I/3) • (A x j*A x k-A x k*A x j))).trace
    t 0 1 2+t 1 2 0+t 2 0 1=0 := by
  intro d t
  have dz (i j : Fin 3) : d i j=0 := by ext a b;simp [d]
  have z (i j k : Fin 3) : t i j k=0 := by simp [t,dz,(flat_matrix x j k).eq]
  simp [z]

end OM5.BundleMagnetic
