import OM5.BundleAdjoint
import OM5.BundleFrameLevel
import OM5.BundleGaugeSmooth

/-!
# Trace normalization on the generic wall torus

The cut-cube transport acts in a single SU(3) factor. We evaluate its
right logarithmic derivatives in the adjoint branching model of
`OM5.BundleLevel.branchingTrace`. The comparison with the periodic
27-dimensional potential uses the actual change of frame.
-/

noncomputable section
namespace WallTraceReduction
open OM5
open BundleFrame (cubic changed comm integral torusPath tr3)
open BundleFrame.Exceptional (fullTransport periodicFrame)
open BundleFrame.Level (Parameters cartan embedCartan weight27)
open BundleProjector (Cube coeff coeff_lie)
open scoped Matrix

set_option backward.isDefEq.respectTransparency false

/-- The HW normalization on the six-dimensional standard Cartan. Here
    `adjointTrace` already includes division of the root trace by thirty. -/
theorem hw_trace_on_cartan (s t u v : Parameters) :
    (Matrix.diagonal (weight27 (cartan s t)) *
      Matrix.diagonal (weight27 (cartan u v))).trace / 3 =
      BundleLevel.adjointTrace (embedCartan s t) (embedCartan u v) := by
  rw [BundleFrame.Level.actual_trace]
  linarith only [BundleFrame.Level.e8_normalization s t u v]

/-- The archive defines `coeff` as minus the right logarithmic derivative
    of its explicit 3-by-3 transport on the cut cube. -/
def cutLog (i : Fin 3) (p : Cube) := -coeff i p

/-- The ordered component tr(Lσ [Lu,Lv]), with tr = Tr₂₄₈/30 evaluated
    by restricting the adjoint branching model to this SU(3) factor. -/
def cutAdjointCubic (p : Cube) : ℂ :=
  BundleLevel.branchingTrace (cutLog 2 p) (comm (cutLog 0 p) (cutLog 1 p)) / 30

/-- The reference gauge Chern–Simons integral from the cut transport, in
    orientation du ∧ dv ∧ dσ. -/
def cutAdjointCS : ℂ :=
  (-(1 : ℂ) / (16 * (Real.pi : ℂ)^2)) * integral cutAdjointCubic

private theorem block_cubic (p : Cube) :
    cubic BundleFrame.Weyl.transport p = (3 / 2 : ℂ) * cutAdjointCubic p := by
  have hz : (cutLog 2 p).trace = 0 := by
    rw [cutLog, Matrix.trace_neg, (coeff_lie 2 p).2, neg_zero]
  have h : cubic BundleFrame.Weyl.transport p =
      3 * tr3 (cutLog 2 p) (cutLog 0 p) (cutLog 1 p) := by
    unfold cubic cutLog
    simp only [BundleFrame.Weyl.R_adapted, BundleFrame.Weyl.adapted_cubic]
  rw [h, cutAdjointCubic, BundleLevel.primitive_trace _ _ hz]
  unfold tr3
  ring

private theorem integrated_block :
    integral (cubic BundleFrame.Weyl.transport) =
      (3 / 2 : ℂ) * integral cutAdjointCubic := by
  unfold integral
  simp_rw [block_cubic]
  simp only [intervalIntegral.integral_const_mul]

/-- This route uses the single-factor cube integral, independently of
    the numerical conclusion about the full 27-dimensional potential. -/
theorem cut_adjoint_period : cutAdjointCS = -(1 / 3 : ℂ) := by
  have h := BundleFrame.Weyl.normalized_periodic
  rw [BundleFrame.Weyl.same_block_integral, integrated_block] at h
  have hpi : (Real.pi : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr Real.pi_ne_zero
  calc
    cutAdjointCS = (-(1 : ℂ) / (24 * (Real.pi : ℂ)^2)) *
        ((3 / 2 : ℂ) * integral cutAdjointCubic) := by
          unfold cutAdjointCS
          field_simp [hpi] <;> ring
    _ = -(1 / 3 : ℂ) := by simpa only [neg_div] using h

/-- Compare the periodic Hermitian integral to the cut calculation by
    the frame-change identity, before inserting either numerical answer. -/
theorem periodic27_eq_cut_adjoint : integral BundleGaugeCS.density = cutAdjointCS := by
  change integral (BundleGaugeChange.hermitian BundleGaugeCS.V) = _
  rw [BundleGaugeChange.ordinary_form]
  change (-(1 : ℂ) / (48 * (Real.pi : ℂ)^2)) *
    integral (changed (torusPath BundleCubicWeights.X BundleCubicWeights.Y)
      fullTransport) = _
  rw [BundleFrame.periodic_integral periodicFrame]
  have h : integral (cubic fullTransport) =
      2 * integral (cubic BundleFrame.Weyl.transport) := by
    unfold integral
    simp_rw [BundleFrame.Exceptional.full_cubic]
    simp only [intervalIntegral.integral_const_mul]
  rw [h, integrated_block, cutAdjointCS]
  have hpi : (Real.pi : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr Real.pi_ne_zero
  field_simp [hpi] <;> ring

#print axioms hw_trace_on_cartan
#print axioms periodic27_eq_cut_adjoint
#print axioms cut_adjoint_period

end WallTraceReduction
