module
public import OM5.BundleFrame

/-! An explicit change of frame in any simultaneous eigenbasis for the two
edge matrices. Its endpoint multipliers and coordinate logs are calculated. -/
@[expose] public noncomputable section
namespace OM5.BundleFrame
open Matrix BundleProjector
set_option backward.isDefEq.respectTransparency false
variable {N : Type*} [Fintype N] [DecidableEq N]

def diagPath (X Y : N→ℂ) (p : Cube) : Mat N :=
  diagonal fun j=>phase (X j) (p 0)*phase (Y j) (p 1)

theorem diagPath_reg (X Y : N→ℂ) (k : ℕ) : Reg k (diagPath X Y) := by
  intro a b
  have co : ContDiff ℝ k Complex.ofReal := Complex.ofRealCLM.contDiff
  by_cases h : a=b
  · subst b; simp only [diagPath,diagonal_apply_eq,phase];fun_prop
  · simp [diagPath,diagonal_apply_ne _ h,contDiff_const]

theorem diagInv (X Y : N→ℂ) (p : Cube) : diagPath X Y p*diagPath (-X) (-Y) p=1 := by
  rw [diagPath,diagPath,diagonal_mul_diagonal,←diagonal_one]
  congr 1;funext j
  change (phase (X j) _*phase (Y j) _)*(phase (-(X j)) _*phase (-(Y j)) _)=1
  calc _=(phase (X j) _*phase (-(X j)) _)*(phase (Y j) _*phase (-(Y j)) _) := by ring
       _=1 := by rw [phase_cancel,phase_cancel,mul_one]

def torusPath (X Y : N→ℂ) : Transport N where
  val := diagPath X Y
  inv := diagPath (-X) (-Y)
  smooth := diagPath_reg X Y 2 
  smoothInv := diagPath_reg (-X) (-Y) 1
  mulInv := diagInv X Y
  invMul p := by simpa only [neg_neg] using diagInv (-X) (-Y) p

def logVector (X Y : N→ℂ) : Fin 3→(N→ℂ) := ![X,Y,0]
def edgeVector (X Y : N→ℂ) : Fin 3→(N→ℂ) :=
  ![fun j=>phase (-(X j)) 1,fun j=>phase (-(Y j)) 1,fun _=>1]

theorem diag_commute (x y : N→ℂ) : (diagonal x:Mat N)*diagonal y=diagonal y*diagonal x := by
  simp only [diagonal_mul_diagonal];congr 1;funext i;exact mul_comm _ _

private theorem derivative_slot (X Y : N→ℂ) (i : Fin 3) (p : Cube) :
    D i (diagPath X Y) p=diagPath X Y p*diagonal (logVector X Y i) := by
  ext a b
  rw [diagPath,diagonal_mul_diagonal]
  by_cases eq : a=b
  · subst b
    change fderiv ℝ (fun x=>diagPath X Y x a a) p (e i)=_
    simp only [diagPath,diagonal_apply_eq,Pi.mul_apply]
    have h := ((phase_jet (X a) (p 0)).hasFDerivAt.comp p (ContinuousLinearMap.proj (R:=ℝ) (φ:=fun _ : Fin 3=>ℝ) 0).hasFDerivAt)
    have k := ((phase_jet (Y a) (p 1)).hasFDerivAt.comp p (ContinuousLinearMap.proj (R:=ℝ) (φ:=fun _ : Fin 3=>ℝ) 1).hasFDerivAt)
    have d := congrArg (fun t : Cube →L[ℝ] ℂ=>t (e i)) (h.mul k).fderiv
    fin_cases i <;> simpa [Function.comp_def,e,logVector,Pi.single_apply,Complex.real_smul,mul_assoc,mul_comm,mul_left_comm] using! d
  · simp [D,diff,diagPath,diagonal_apply_ne _ eq]

theorem torus_left (X Y : N→ℂ) (i : Fin 3) (p : Cube) :
    L (torusPath X Y) i p=diagonal (logVector X Y i) := by
  change diagPath (-X) (-Y) p*D i (diagPath X Y) p=_
  have rev : diagPath (-X) (-Y) p*diagPath X Y p=1 := (torusPath X Y).invMul p
  rw [derivative_slot,←mul_assoc,rev,one_mul]

theorem torus_undo (X Y : N→ℂ) (i : Fin 3) (p : Cube) :
    diagPath X Y (Function.update p i 1)*diagonal (edgeVector X Y i)=diagPath X Y (Function.update p i 0) := by
  fin_cases i <;> simp only [diagPath,diagonal_mul_diagonal] <;> congr 1 <;> funext j <;>
    simp [Function.update,edgeVector,phase,←Complex.exp_add,←add_mul] <;> ring

/-- This version requires only the face identities for the original
right logarithms in a common diagonal basis, with no change of frame supplied. -/
def diagonalFrame (X Y : N→ℂ) (f : Transport N) (glue : ∀ i j (p : Cube),
    R f j (Function.update p i 1)*diagonal (edgeVector X Y i)=
      diagonal (edgeVector X Y i)*R f j (Function.update p i 0)) : FrameData (torusPath X Y) f where
  logs i := diagonal (logVector X Y i)
  edge i := diagonal (edgeVector X Y i)
  zeroSigma := by simp [logVector]
  commonTorus := diag_commute _ _
  leftLog := torus_left X Y
  edgeComm _ _ := diag_commute _ _
  intertwine := glue
  undo := torus_undo X Y

end OM5.BundleFrame
