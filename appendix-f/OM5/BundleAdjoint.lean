module
public import OM5.BundleRootTrace
public import Mathlib.LinearAlgebra.Matrix.Trace
public import Mathlib.LinearAlgebra.Matrix.Kronecker

/-! The single-factor weight branching and the normalized trace on
noncommuting traceless matrices. Dynkin labels use integral pairings
with the two simple coroots. -/
@[expose] public section
namespace OM5.BundleLevel
open WallColour Matrix
open scoped Kronecker Matrix

def weight (i : Fin 4) (r : Coord) : ℤ×ℤ := (dot r (simpleA i),dot r (simpleB i))
def fund : List (ℤ×ℤ) := [(4,0),(-4,4),(0,-4)]
def anti : List (ℤ×ℤ) := [(-4,0),(4,-4),(0,4)]
def adjRoots : List (ℤ×ℤ) := [(8,-4),(-4,8),(4,4),(-8,4),(4,-8),(-4,-4)]
def labels := [(0,0)]++fund++anti++adjRoots
def multi (w : ℤ×ℤ) := if w=(0,0) then 80 else if w∈fund++anti then 27 else 1
def adjWeights (i : Fin 4) := List.replicate 8 (0,0)++roots.map (weight i)

set_option maxRecDepth 18000 in
set_option maxHeartbeats 4500000 in
theorem branching : ∀ i : Fin 4, (adjWeights i).all (fun w=>decide (w∈labels))=true ∧
    labels.all (fun w=>(adjWeights i).count w==multi w)=true := by decide +kernel

abbrev M := Matrix (Fin 3) (Fin 3) ℂ
abbrev E := Matrix (Fin 3×Fin 3) (Fin 3×Fin 3) ℂ

/-- The action X ↦ AX − XA on all endomorphisms, including the scalar
direction where the action is zero. -/
noncomputable def commutatorAction (A : M) : E := A ⊗ₖ (1:M)-(1:M) ⊗ₖ Aᵀ

theorem commutator_pair (A B : M) :
    (commutatorAction A*commutatorAction B).trace=6*(A*B).trace-2*A.trace*B.trace := by
  simp only [commutatorAction,sub_mul,mul_sub,trace_sub,←mul_kronecker_mul,trace_kronecker,
    mul_one,one_mul,trace_one,Fintype.card_fin,trace_transpose,←transpose_mul]
  rw [trace_mul_comm B A]
  push_cast;ring

/-- The trace on 8 ⊕ 27·3 ⊕ 27·3* ⊕ 78·1. Adding the scalar
direction to the adjoint summand leaves its Killing trace unchanged. -/
noncomputable def branchingTrace (A B : M) : ℂ :=
  (commutatorAction A*commutatorAction B).trace+
    27*(A*B).trace+27*((-Aᵀ)*(-Bᵀ)).trace

theorem primitive_trace (A B : M) (hA : A.trace=0) :
    branchingTrace A B/30=2*(A*B).trace := by
  rw [branchingTrace,commutator_pair,hA,neg_mul_neg,←transpose_mul,trace_transpose,trace_mul_comm B A]
  ring

end OM5.BundleLevel
