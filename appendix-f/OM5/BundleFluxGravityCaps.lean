module
public import OM5.BundleFluxGravitySmall
public import OM5.BundleFluxCaps
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Complex

/-! Explicit equivariant section of the four sign-coordinate directions of
the small test, with its boundary values and an extension on a product cap.
The data concern this concrete bundle, without implementing relative
Stiefel--Whitney or differential-cohomology evaluation. -/
@[expose] public noncomputable section
namespace OM5.BundleFluxGravity
open BundleFlux Real

def phaseC (s : ℝ) := cos (2*π*s)
def phaseS (s : ℝ) := sin (2*π*s)

theorem phase_half (t : ℝ) : phaseC (t+1/2)= -phaseC t ∧ phaseS (t+1/2)= -phaseS t := by
  unfold phaseC phaseS
  rw [show 2*π*(t+1/2)=2*π*t+π by ring,cos_add_pi,sin_add_pi];simp

theorem phase_unit (t : ℝ) (j : ℤ) : phaseC (t+j)=phaseC t ∧ phaseS (t+j)=phaseS t := by
  unfold phaseC phaseS
  rw [show 2*π*(t+j)=2*π*t+j*(2*π) by ring,cos_add_int_mul_two_pi,sin_add_int_mul_two_pi];simp

/-- The product-boundary normal coordinates, and their unit-quaternion
rotation. On the disk interior the third quaternion coefficient can be positive. -/
def rotateNormal (a b k : ℝ) (n : Three) : Four :=
  ![a*n 0-b*n 1-k*n 2,b*n 0+a*n 1,k*n 0+a*n 2,k*n 1-b*n 2]

def normal (r : Four) : Three := ![phaseC (r 0),phaseC (r 1),r 3-1/4]
def sectionValue (r : Four) : Four := rotateNormal (phaseC (r 2)) (-phaseS (r 2)) 0 (normal r)

theorem rotation_length (a b k : ℝ) (n : Three) :
    (∑i,rotateNormal a b k n i^2)=(a^2+b^2+k^2)*(∑i,n i^2) := by
  simp [rotateNormal,Fin.sum_univ_succ];ring

theorem length_one (t : ℝ) : phaseC t^2+phaseS t^2=1 := by
  simpa [phaseC,phaseS,add_comm] using sin_sq_add_cos_sq (2*π*t)

theorem section_length (r : Four) :
    (∑i,sectionValue r i^2)=phaseC (r 0)^2+phaseC (r 1)^2+(r 3-1/4)^2 := by
  unfold sectionValue
  rw [rotation_length,neg_sq,length_one]
  simp [normal,Fin.sum_univ_succ,add_assoc]

theorem section_equivariance (r : Four) :
    sectionValue (exchange r)=sectionValue r ∧ sectionValue (glide r)= -sectionValue r := by
  have ce (s : ℝ) : phaseC (-s)=phaseC s := by simp [phaseC,mul_neg]
  have eC (q : ℝ) : phaseC (q+2⁻¹)= -phaseC q := by simpa using (phase_half q).1
  have eS (q : ℝ) : phaseS (q+2⁻¹)= -phaseS q := by simpa using (phase_half q).2
  constructor <;> funext i <;> fin_cases i <;>
    simp [sectionValue,normal,exchange,glide,rotateNormal,eC,eS,ce] <;> ring

theorem section_deck (r : Four) (j : Fin 3→ℤ) :
    sectionValue (![r 0+j 0,r 1+j 1,r 2+j 2,r 3])=sectionValue r := by
  funext i;fin_cases i <;> simp [sectionValue,normal,rotateNormal,(phase_unit _ _).1,(phase_unit _ _).2]

theorem phase_zero_fixed (t : ℝ) :
    phaseC t=0 ↔ -((t:UnitAddCircle)+halfTurn)=(t:UnitAddCircle) := by
  have e : (-((t:UnitAddCircle)+halfTurn)=(t:UnitAddCircle)) ↔
      ((2*t+1/2 : ℝ):UnitAddCircle)=0 := by
    rw [show 2*t+1/2=t+(t+1/2) by ring,AddCircle.coe_add]
    change (-(↑t+halfTurn)=(t:UnitAddCircle)) ↔ (↑t+(↑t+halfTurn)=0)
    exact ⟨fun h=>(congrArg (fun x=>x+((t:UnitAddCircle)+halfTurn)) h.symm).trans (neg_add_cancel _),fun h=> (eq_neg_of_add_eq_zero_left h).symm⟩
  rw [e,AddCircle.coe_eq_zero_iff,phaseC,Real.cos_eq_zero_iff]
  constructor
  · rintro ⟨j,h⟩
    refine ⟨j+1,?_⟩
    simp only [zsmul_eq_mul,mul_one,Int.cast_add,Int.cast_one]
    apply mul_right_cancel₀ Real.pi_ne_zero
    linear_combination -h
  · rintro ⟨j,h⟩
    refine ⟨j-1,?_⟩
    simp only [zsmul_eq_mul,mul_one] at h
    push_cast
    linear_combination -π*h

theorem section_zeros (r : Four) :
    sectionValue r=0 ↔ ∃ a b s, periodize r=cap a b s := by
  rw [←singular_circles]
  constructor
  · intro h
    have e:=section_length r
    rw [h] at e
    simp at e
    have hu : phaseC (r 0)=0 := by nlinarith only [e,sq_nonneg (phaseC (r 1)),sq_nonneg (r 3-1/4)]
    have hv : phaseC (r 1)=0 := by nlinarith only [e,sq_nonneg (phaseC (r 0)),sq_nonneg (r 3-1/4)]
    have hz : r 3=1/4 := by nlinarith only [e,sq_nonneg (phaseC (r 0)),sq_nonneg (phaseC (r 1))]
    apply Prod.ext
    · funext i;fin_cases i
      · exact (phase_zero_fixed _).mp hu
      · exact (phase_zero_fixed _).mp hv
      · change ((r 2:UnitAddCircle)+halfTurn)+halfTurn=(r 2:UnitAddCircle)
        rw [add_assoc,halfTurn_twice,add_zero]
    · change 1/2-r 3=r 3; rw [hz];norm_num
  · intro h
    have hu := (phase_zero_fixed (r 0)).mpr (congrArg (fun p : Torus×ℝ=>p.1 0) h)
    have hv := (phase_zero_fixed (r 1)).mpr (congrArg (fun p : Torus×ℝ=>p.1 1) h)
    have hz := congrArg Prod.snd h
    change 1/2-r 3=r 3 at hz
    have ht : r 3=1/4 := by linarith only [hz]
    funext i;fin_cases i <;> simp [sectionValue,rotateNormal,normal,hu,hv,ht]

def capValue (a b : ℝ) (n : Three) : Four := rotateNormal a b (sqrt (1-(a^2+b^2))) n

theorem cap_length (a b : ℝ) (h : a^2+b^2≤1) (n : Three) :
    (∑ i,capValue a b n i^2)=∑i,n i^2 := by
  rw [capValue,rotation_length,sq_sqrt (by linarith),show a^2+b^2+(1-(a^2+b^2))=1 by ring,one_mul]

theorem cap_nonzero (a b : ℝ) (h : a^2+b^2≤1) (n : Three) (hn : 0<∑i,n i^2) :
    capValue a b n≠0 := by
  intro e
  have l:=cap_length a b h n
  simp [e] at l
  linarith

theorem cap_antipodal (a b : ℝ) (n : Three) : capValue a b (-n)= -capValue a b n := by
  funext i;fin_cases i <;> simp [capValue,rotateNormal] <;> ring

theorem cap_matches (r : Four) :
    capValue (phaseC (r 2)) (-phaseS (r 2)) (normal r)=sectionValue r := by
  simp [capValue,sectionValue,length_one]


def wallSection (t u v s : ℝ) : Four := rotateNormal (phaseC s) (-phaseS s) 0
  ![t*phaseC u,t*phaseC v,-1/4]

theorem wall_starts (u v s : ℝ) : wallSection 1 u v s=sectionValue ![u,v,s,0] := by
  simp [wallSection,sectionValue,normal,neg_div]

theorem wall_never_zero (t u v s : ℝ) : wallSection t u v s≠0 := by
  intro h
  have e := rotation_length (phaseC s) (-phaseS s) 0 (![t*phaseC u,t*phaseC v,-1/4])
  change (∑i,wallSection t u v s i^2)=_ at e
  rw [h] at e
  simp [length_one,Fin.sum_univ_succ] at e
  nlinarith only [e, sq_nonneg (t*phaseC u),sq_nonneg (t*phaseC v)]

def pad (v : Four) : Six := ![v 0,v 1,v 2,v 3,0,0]

theorem wall_constant_in_descending_frame (u v s : ℝ) :
    rot s (pad (wallSection 0 u v s))= ![0,0,-1/4,0,0,0] := by
  funext i;fin_cases i <;> simp [wallSection,rot,pad,rotateNormal,phaseC,phaseS] <;>
    first | (ring; done) | linear_combination -1/4*sin_sq_add_cos_sq (2*π*s)

theorem continuous_wall_homotopy : Continuous (fun r : Four=>wallSection (r 0) (r 1) (r 2) (r 3)) := by
  unfold wallSection rotateNormal phaseC phaseS
  fun_prop

theorem continuous_sectionValue : Continuous sectionValue := by
  unfold sectionValue rotateNormal normal phaseC phaseS
  fun_prop

theorem continuous_capValue : Continuous (fun (p : (ℝ×ℝ)×Three)=>capValue p.1.1 p.1.2 p.2) := by
  unfold capValue rotateNormal
  fun_prop

end OM5.BundleFluxGravity
