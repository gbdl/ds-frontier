import OM5.BundleGaugeMonodromy
import WallTraceReduction

/-!
# Clock and shift background on the generic HW wall torus

The statement `generic_wall_background` uses the same 27-dimensional
transport for the face data, the periodic gauge potential and the integral.
The coordinate order is (u, v, σ), with t = s = σ.
-/

noncomputable section
namespace GenericWallBackground
open OM5
open BundleProjector (Cube e)
open BundleFrame (Mat D comm)
open BundleGaugeCS (potential)
open scoped Matrix Kronecker
set_option backward.isDefEq.respectTransparency false

abbrev Mat3 := Mat (Fin 3)
abbrev Index27 := BundleFrame.Cubic.Index
abbrev Transport27 := BundleFrame.Transport Index27
abbrev Potential := Fin 3 → Cube → Mat Index27
abbrev wallTransport := BundleGaugeCS.V

def ζ : ℂ := Complex.exp (2 * Real.pi * Complex.I / 3)
def clock : Mat3 := Matrix.diagonal ![1, ζ, ζ^2]
def shift : Mat3 := !![0,0,1; 1,0,0; 0,1,0]

/-- Matrix of (K,K,K) in the chosen 27-dimensional basis. -/
def inAllThree (K : Mat3) : Mat Index27 :=
  BundleFrame.Exceptional.adapt (BundleFrame.Exceptional.edge27 K)

/-- Matrix of the return (Z,I,I) in the same basis. -/
def inFirst (Z : Mat3) : Mat Index27 :=
  BundleFrame.Exceptional.liftToFrame Z 1

/-- e i is one unit step in direction i. C and S are face identifications,
    so they undo the right multipliers of T; Z is already a return matrix. -/
def HasWallGluing (T : Transport27) (C S Z : Mat3) : Prop :=
  (∀ p : Cube, p 0 = 0 → T.val (p + e 0) * inAllThree C = T.val p) ∧
  (∀ p : Cube, p 1 = 0 → T.val (p + e 1) * inAllThree S = T.val p) ∧
  (∀ p : Cube, p 2 = 0 → T.val (p + e 2) = T.val p * inFirst Z)

/-- Each coefficient agrees on opposite faces of the unit cube. -/
def PeriodicOnFaces (A : Potential) : Prop :=
  ∀ (i j : Fin 3) (p : Cube),
    A j (Function.update p i 1) = A j (Function.update p i 0)

/-- One cyclic term of Tr₂₇(A ∧ dA − (2i/3) A ∧ A ∧ A). -/
def cyclicTerm (A : Potential) (p : Cube) (i j k : Fin 3) : ℂ :=
  (A i p * (D j (A k) p - D k (A j) p -
    (2 * Complex.I / 3) • comm (A j p) (A k p))).trace

/-- Integral over the oriented unit cube (u, v, σ). -/
def chernSimons (A : Potential) : ℂ :=
  BundleFrame.integral fun p =>
    (1 / (48 * (Real.pi : ℂ)^2)) *
      (cyclicTerm A p 0 1 2 + cyclicTerm A p 1 2 0 + cyclicTerm A p 2 0 1)

open BundleGaugeChange (edge kPath)
open BundleFrame.Exceptional (genX genY)

private theorem face_cancels_return (i : Fin 3) : kPath (e i) * edge i = 1 := by
  have z : Function.update (0 : Cube) i 0 = 0 := Function.update_eq_self ..
  have o : Function.update (0 : Cube) i 1 = e i := by
    funext k
    by_cases h : k = i
    · subst k; simp [e]
    · simp [e, Function.update_of_ne h, Pi.single_eq_of_ne h]
  simpa [z, o, BundleFrame.diagPath, BundleProjector.phase]
    using BundleFrame.torus_undo genX genY i (0 : Cube)

open Matrix BundleFrame.Weyl BundleFrame.Exceptional in
private theorem repeated_edge (K : Mat3) (d : I₉ → ℂ)
    (h : (K ⊗ₖ conjugate K) * basis = basis * diagonal d) :
    inAllThree K = diagonal (fun k : Index27 => d k.1) := by
  unfold inAllThree adapt
  rw [mul_assoc, eigen_edge K d h, ← mul_assoc, BundleFrame.Exceptional.inverse.1, one_mul]

private theorem clock_edge : inAllThree clock = edge 0 := by
  unfold edge
  rw [BundleCubicWeights.edge_matrices.1]
  exact repeated_edge clock (fun k => BundleFrame.Weyl.χ k.1)
    BundleFrame.Weyl.joint_eigenbasis.1

open BundleFrame.Exceptional in
private theorem shift_edge : inAllThree shift = edge 1 := by
  unfold edge
  rw [BundleCubicWeights.edge_matrices.2.1]
  apply repeated_edge shift (fun k => BundleFrame.Weyl.χ (-k.2))
  have h : conjugate shift = shift := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [conjugate, shift]
  rw [h]
  exact BundleFrame.Weyl.joint_eigenbasis.2

private theorem face_data : HasWallGluing wallTransport clock shift (ζ • 1) := by
  refine ⟨?_, ?_, ?_⟩
  · intro p _
    rw [BundleGaugeChange.u_monodromy, clock_edge, mul_assoc,
      face_cancels_return, mul_one]
  · intro p hp
    have l : -1/4 ≤ p 1 := by rw [hp]; norm_num
    have h : p 1 ≤ 1/4 := by rw [hp]; norm_num
    rw [BundleGaugeChange.v_monodromy p l h, shift_edge, mul_assoc,
      face_cancels_return, mul_one]
  · intro p _
    exact BundleGaugeChange.sigma_monodromy p

theorem generic_wall_background :
    HasWallGluing wallTransport clock shift (ζ • 1) ∧
    PeriodicOnFaces (potential wallTransport) ∧
    chernSimons (potential wallTransport) = -(1 / 3) := by
  refine ⟨face_data, BundleGaugeCS.periodic, ?_⟩
  change BundleFrame.integral BundleGaugeCS.density = -(1 / 3 : ℂ)
  exact BundleGaugeCS.cubic_model

/-- The same periodic potential, evaluated with the restricted adjoint
    trace on the cut-cube transport, gives the same signed period. -/
theorem generic_wall_trace_reduction :
    chernSimons (potential wallTransport) = WallTraceReduction.cutAdjointCS ∧
    WallTraceReduction.cutAdjointCS = -(1 / 3 : ℂ) := by
  constructor
  · change BundleFrame.integral BundleGaugeCS.density = WallTraceReduction.cutAdjointCS
    exact WallTraceReduction.periodic27_eq_cut_adjoint
  · exact WallTraceReduction.cut_adjoint_period

#print axioms generic_wall_background
#print axioms generic_wall_trace_reduction

end GenericWallBackground
