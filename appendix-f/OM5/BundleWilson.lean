module
public import OM5.BundleHolonomy
public import Mathlib.Analysis.SpecialFunctions.Complex.Log

/-! Allowed values of the continuously parametrized third holonomy
before imposing the shift identification on the flat bundle. -/
@[expose] public noncomputable section
namespace OM5.BundleHolonomy
open PhysicalWall Matrix
open scoped ComplexConjugate

def phase (a : ℝ) : ℂ := Complex.exp (((2*Real.pi*a/3:ℝ):ℂ)*Complex.I)

@[simp] theorem phase_add (a b : ℝ) : phase (a+b)=phase a*phase b := by
  unfold phase; rw [←Complex.exp_add]; congr 1; push_cast; ring

@[simp] theorem phase_zero : phase 0=1 := by simp [phase]
@[simp] theorem phase_one : phase 1=zeta := by
  unfold phase zeta; congr 1; push_cast; ring

theorem phase_unit (a : ℝ) : phase a * star (phase a)=1 := by
  change phase a * conj (phase a)=1
  rw [Complex.mul_conj']
  simp [phase,Complex.norm_exp]

def wilsonMatrix (a : ℝ) : M := Matrix.diagonal ![phase a,phase a,phase (-2*a)]
def wilsonSU (a : ℝ) : SU := ⟨wilsonMatrix a,diagonal_unit _ _ _ (phase_unit _) (phase_unit _)
  (phase_unit _) (by rw [←phase_add,←phase_add,show a+a+ -2*a=0 by ring,phase_zero])⟩
def wilson (a : ℝ) : Triple := ![wilsonSU a,1,1]

private theorem equal_entries (a : ℝ) : phase a=phase (-2*a) ↔ ∃k : ℤ,a=k := by
  unfold phase
  rw [Complex.exp_eq_exp_iff_exists_int]
  constructor
  · rintro ⟨k,e⟩
    refine ⟨k,?_⟩
    have h:=congrArg Complex.im e
    simp [Complex.add_im,Complex.mul_im] at h
    apply (mul_right_inj' Real.pi_ne_zero).mp
    linarith only [h]
  · rintro ⟨k,rfl⟩
    exact ⟨k,by push_cast; ring⟩

theorem quantized (a : ℝ) : Commute (mapH sv) (mapH (wilson a)) ↔ ∃ k : ℤ,a=k := by
  rw [←equal_entries]
  constructor
  · intro comm
    have h : mapH (sv*wilson a)=mapH (wilson a*sv) := by simpa only [mapH,map_mul] using comm.eq
    obtain ⟨k,hk⟩ := (QuotientGroup.eq_iff_div_mem.mp h)
    have h1 := congrFun hk 1
    change Z^k=(S*1)/(1*S) at h1
    simp only [mul_one,one_mul,div_self'] at h1
    have h0 := congrFun hk 0
    change Z^k=(S*wilsonSU a)/(wilsonSU a*S) at h0
    have m := div_eq_one.mp (h0.symm.trans h1)
    have v := congrArg (fun g:SU=>(g:M) 0 2) m
    simpa [S,wilsonSU,wilsonMatrix,cycle,Matrix.mul_apply,Matrix.vecMul,dotProduct,Fin.sum_univ_succ] using v.symm
  · intro h
    have c : Commute sv (wilson a) := by
      show sv*wilson a=wilson a*sv
      funext i
      fin_cases i
      · apply Subtype.ext
        change cycle*wilsonMatrix a=wilsonMatrix a*cycle
        ext i j
        fin_cases i <;> fin_cases j <;> simp [wilsonMatrix,cycle,Matrix.mul_apply,Fin.sum_univ_succ,h]
      · exact mul_one S |>.trans (one_mul S).symm
      · exact mul_one S |>.trans (one_mul S).symm
    exact c.map _

theorem chosen_holonomy : wilson 1=wz := by
  have e := (equal_entries 1).mpr ⟨1,by norm_num⟩
  funext i; fin_cases i
  · apply Subtype.ext
    change wilsonMatrix 1=(Z:M)
    have z : phase (-2)=zeta := by simpa using e.symm
    simp [wilsonMatrix,Z,z]
  all_goals rfl

end OM5.BundleHolonomy
