module
public import OM5.BundleFluxShift
public import OM5.BundleFluxGravityCaps

/-! Normal tube of the x,y,t witness. An explicit trivialization removes
the stabilizing B-glide rotation. The remaining target reflection is
exactly the intrinsic coefficient twist. A fibrewise collapse to S⁴
has one positive transverse zero per witness sheet. -/
@[expose] public noncomputable section
namespace OM5.BundleFlux
open ModeInventory BundleFluxGravity Real

def nSign (g : Generator) (v : Four) : Four := match g with
  | .a => ![-v 0,v 1,-v 2,v 3]
  | .b => ![v 0,-v 1,-v 2,v 3]
  | .p | .omega => ![v 0,v 1,v 2,-v 3]

def nx (g : Generator) (x : ℝ) : ℝ := match g with
  | .a=> -x | .b=>x+1/2 | .p | .omega=>x

theorem actual_normal_derivative (g : Generator) (w : Seven) :
    (![tangent g w 2,tangent g w 3,tangent g w 5,tangent g w 6] : Four)=
      nSign g ![w 2,w 3,w 5,w 6] := by cases g <;> rfl

theorem actual_x (g : Generator) (p : Seven) : coverMap g p 0=nx g (p 0) := by cases g <;> rfl

def nrot (x : ℝ) (v : Four) : Four :=
  ![v 0,phaseC x*v 1-phaseS x*v 2,phaseS x*v 1+phaseC x*v 2,v 3]

def tubeFrame (l : Label) (x : ℝ) (v : Four) : Four :=
  if xor l.1 l.2.1 then nrot (-x) (nSign .a v) else nrot x v

def targetSign (g : Generator) (v : Four) : Four :=
  if cParity g then ![v 0,v 1,v 2,-v 3] else v

theorem tube_descent (g : Generator) (l : Label) (x : ℝ) (v : Four) :
    tubeFrame (changeLabel g l) (nx g x) (nSign g v)=targetSign g (tubeFrame l x v) := by
  have f (q : ℝ) : phaseC (q+2⁻¹)= -phaseC q := by simpa using (phase_half q).1
  have h (q : ℝ) : phaseS (q+2⁻¹)= -phaseS q := by simpa using (phase_half q).2
  have nc (q : ℝ) : phaseC (-q)=phaseC q := by simp [phaseC,mul_neg]
  have ns (q : ℝ) : phaseS (-q)= -phaseS q := by simp [phaseS,mul_neg]
  have fc : phaseC (-2⁻¹ + -x)= -phaseC x := by rw [←neg_add_rev,nc,f]
  have fs : phaseS (-2⁻¹ + -x)=phaseS x := by rw [←neg_add_rev,ns,h,neg_neg]
  obtain ⟨s,w,p⟩:=l
  cases g <;> cases s <;> cases w <;> funext i <;> fin_cases i <;>
    simp [tubeFrame,nSign,nrot,targetSign,nx,cParity,changeLabel,f,h,nc,ns,fc,fs] <;> ring

theorem tube_deck (l : Label) (x : ℝ) (j : ℤ) (v : Four) :
    tubeFrame l (x+j) v=tubeFrame l x v := by
  have nc (q : ℝ) : phaseC (-q)=phaseC q := by simp [phaseC,mul_neg]
  have ns (q : ℝ) : phaseS (-q)= -phaseS q := by simp [phaseS,mul_neg]
  have fc : phaseC (-(j:ℝ)+ -x)=phaseC x := by rw [←neg_add_rev,nc,(phase_unit _ _).1]
  have fs : phaseS (-(j:ℝ)+ -x)= -phaseS x := by rw [←neg_add_rev,ns,(phase_unit _ _).2]
  unfold tubeFrame
  split <;> funext i <;> fin_cases i <;> simp [nrot,nc,ns,fc,fs,(phase_unit _ _).1,(phase_unit _ _).2]

def radiusSq (v : Four) := ∑i,v i^2

theorem frame_radius (l : Label) (x : ℝ) (v : Four) : radiusSq (tubeFrame l x v)=radiusSq v := by
  unfold tubeFrame
  split <;> simp [radiusSq,nrot,nSign,Fin.sum_univ_succ] <;>
    linear_combination (v 1^2+v 2^2)*(length_one _)

theorem frame_orientation (l : Label) (x : ℝ) :
    jac (fun j=>tubeFrame l x (basisVector j))=1 := by
  unfold tubeFrame
  by_cases h : xor l.1 l.2.1=true <;> simp only [h,ite_true,ite_false]
  all_goals
    rw [jac,Matrix.det_succ_row_zero]
    simp [Fin.sum_univ_succ,nrot,nSign,basisVector,Matrix.det_fin_three]
    first | linear_combination length_one x | linear_combination length_one (-x)

abbrev SphereCoords := Fin 5→ℝ
def north : SphereCoords := ![0,0,0,0,1]
def south : SphereCoords := ![0,0,0,0,-1]

/-- The complement of the open unit ball goes to the north pole;
the center goes to the south pole. -/
def collapseBall (v : Four) : SphereCoords :=
  let k:=sqrt (1-radiusSq v)
  ![2*k*v 0,2*k*v 1,2*k*v 2,2*k*v 3,1-2*k^2]

theorem outside_ball (v : Four) (h : 1≤radiusSq v) : collapseBall v=north := by
  simp [collapseBall,north,sqrt_eq_zero_of_nonpos (by linarith only [h] : 1-radiusSq v≤0)]

theorem collapse_sphere (v : Four) : ∑i,collapseBall v i^2=1 := by
  by_cases h : 1≤radiusSq v
  · simp [outside_ball v h,north,Fin.sum_univ_succ]
  have k := sq_sqrt (le_of_lt (sub_pos.mpr (lt_of_not_ge h)))
  unfold radiusSq at k
  simp [Fin.sum_univ_succ] at k
  simp [collapseBall,Fin.sum_univ_succ,radiusSq]
  nlinarith only [k,congrArg (fun t : ℝ=>t^2) k]

theorem collapse_center (v : Four) : collapseBall v=south ↔ v=0 := by
  constructor
  · intro eq
    have e := congrFun eq 4
    change 1-2*sqrt (1-radiusSq v)^2= -1 at e
    by_cases h : 1≤radiusSq v
    · rw [sqrt_eq_zero_of_nonpos (by linarith only [h])] at e
      norm_num at e
    have k:=sq_sqrt (le_of_lt (sub_pos.mpr (lt_of_not_ge h)))
    have z : radiusSq v=0 := by linarith only [k,e]
    funext i
    exact (sq_eq_zero_iff.mp (le_antisymm ((Finset.single_le_sum (fun j _=>sq_nonneg (v j))
      (Finset.mem_univ i)).trans (le_of_eq z)) (sq_nonneg _)))
  · rintro rfl; norm_num [collapseBall,radiusSq,south,Fin.sum_univ_succ]

theorem continuous_collapse : Continuous collapseBall := by
  unfold collapseBall radiusSq
  fun_prop

end OM5.BundleFlux
