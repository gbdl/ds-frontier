module
public import OM5.BundleWilson

/-! Cancellation of the projective cocycle by a determinant lift. All
phase choices and logarithms are explicit. The Chern polynomial on the
equal-determinant subgroup restricts to the sum of the three basic forms. -/
@[expose] public noncomputable section
namespace OM5.BundleDeterminantLift
open Matrix BundleHolonomy PhysicalWall

def circle (x : ℝ) : ℂ := Complex.exp (((2*Real.pi*x:ℝ):ℂ)*Complex.I)
theorem circle_add (x y : ℝ) : circle (x+y)=circle x*circle y := by
  unfold circle; rw [←Complex.exp_add]; congr 1; push_cast; ring
theorem circle_int (k : ℤ) : circle k=1 := by
  unfold circle
  convert Complex.exp_int_mul_two_pi_mul_I k using 2 <;> push_cast <;> ring
theorem circle_third : circle (1/3)=zeta := by
  unfold circle zeta; congr 1; push_cast; ring

/-- The scalar correcting the clock has degree ℓ−1/3 before taking det. -/
def slope (ℓ : ℤ) : ℝ := ℓ-1/3
def degree (ℓ : ℤ) : ℤ := 3*ℓ-1
def glue (ℓ : ℤ) (v : ℝ) : M := circle (slope ℓ*v) • clock

theorem corner (ℓ : ℤ) (v : ℝ) : glue ℓ (v+1)*cycle=cycle*glue ℓ v := by
  have cancel : circle (slope ℓ)*zeta=1 := by
    rw [←circle_third,←circle_add,show slope ℓ+1/3=(ℓ:ℝ) by unfold slope;ring,circle_int]
  rw [glue,glue,Matrix.smul_mul,Matrix.mul_smul,clock_shift,smul_smul,
    mul_add,mul_one,circle_add,mul_assoc,cancel,mul_one]

theorem determinant (ℓ : ℤ) (v : ℝ) :
    (glue ℓ v).det=circle ((degree ℓ:ℝ)*v) := by
  have d : clock.det=1 := (mem_specialUnitaryGroup_iff.mp D.property).2
  rw [glue,det_smul,d,Fintype.card_fin,mul_one,show ∀ z : ℂ,z^3=z*z*z by intro z;ring,
    ←circle_add,←circle_add]
  congr 1
  simp [degree,slope];ring

/-- Polarized second Chern polynomial in a pair of curvature components,
with the factors of 2π absorbed into the matrices. -/
def c2 (A B : M) : ℂ := A.trace*B.trace-(A*B).trace
def projected (A : M) : M := A-(A.trace/3) • 1
theorem projected_pair (A B : M) :
    (projected A*projected B).trace=(A*B).trace-A.trace*B.trace/3 := by
  simp [projected,sub_mul,mul_sub,Matrix.smul_mul,Matrix.mul_smul,Matrix.trace_smul,
    Matrix.trace_sub,smul_eq_mul]
  ring

theorem restriction (A B : Fin 3→M)
    (a : ∀i,(A i).trace=(A 1).trace) (b : ∀i,(B i).trace=(B 1).trace) :
    (∑ i,(projected (A i)*projected (B i)).trace)=
      2*(A 1).trace*(B 1).trace-∑ i,c2 (A i) (B i) := by
  simp [projected_pair,c2,Fin.sum_univ_succ]
  rw [a 0,a 2,b 0,b 2]
  ring

/-- Tensor all three rank-three bundles with the same line. -/
theorem common_line {R : Type*} [CommRing R] (d t : R) (s : Fin 3→R) :
    (d+3*t)^2-(∑ i,(s i+2*d*t+3*t^2))=d^2-∑ i,s i := by
  simp [Fin.sum_univ_succ]; ring

def angular (t : ℝ) (m : Fin 3→ℤ) (i : Fin 3) : ℝ :=
  t+m i+if i=0 then 1/3 else 0
theorem endpoint (t : ℝ) (m : Fin 3→ℤ) (i : Fin 3) :
    circle (angular t m i)=circle t*(if i=0 then zeta else 1) := by
  have z : circle 0=1 := by simp [circle]
  by_cases h:i=0 <;> simp only [angular,h,if_true,if_false,circle_add,circle_int,circle_third,z,mul_one]

def central (x : ℝ) : M := (x:ℂ) • 1
theorem central_c2 (x y : ℝ) : c2 (central x) (central y)=((6*x*y:ℝ):ℂ) := by
  simp [central,c2,Matrix.smul_mul,Matrix.trace_smul,smul_eq_mul];ring

/-- Evaluation of c₁(E₁)² − Σc₂(Eᵢ) on the two complementary planes.
The common uv curvature in each rank-three bundle is (d/3)I, and
the integrated radial curvature in factor i is aᵢI. -/
def mixed (d : ℤ) (a : Fin 3→ℝ) : ℂ :=
  2*(central ((d:ℝ)/3)).trace*(central (a 1)).trace-
    ∑ i,c2 (central ((d:ℝ)/3)) (central (a i))

theorem mixed_value (d : ℤ) (a : Fin 3→ℝ) :
    mixed d a=((2*d*(3*a 1-∑ i,a i):ℝ):ℂ) := by
  unfold mixed
  simp only [central_c2]
  simp [central,Matrix.trace_smul,smul_eq_mul,Fin.sum_univ_succ];ring

theorem absolute_phase (ℓ : ℤ) (t : ℝ) (m : Fin 3→ℤ) :
    PhysicalWall.samePeriod (mixed (degree ℓ) (angular t m)).re (-1/3) := by
  refine ⟨2*degree ℓ*(2*m 1-m 0-m 2)-2*ℓ+1,?_⟩
  rw [mixed_value,Complex.ofReal_re]
  simp [degree,angular,Fin.sum_univ_succ]
  ring

end OM5.BundleDeterminantLift
