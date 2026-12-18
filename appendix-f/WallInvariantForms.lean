import OM5.BundleFrameLevel
import OM5.BundleRootTrace

/-!
# Extending the wall Cartan trace comparison

For a compact Lie algebra every element is conjugate into a fixed Cartan.
Consequently two invariant symmetric trace forms can be compared on squares of
individual Cartan elements, then on arbitrary pairs by real polarization.
This module uses the actual 27 weights and the actual 240 nonzero adjoint
weights in the archive. The other eight adjoint weights vanish on the Cartan.

The group, its adjoint action, and its shared Cartan realization are parameters.
Identifying a particular compact group and its two representations with these
data is a separate mathematical step. No Chern–Simons period is an input.
-/

noncomputable section
namespace WallInvariantForms
open OM5
open OM5.BundleFrame.Level (Parameters cartan embedCartan weight27)

private def diagonal27 (s t : Parameters) :=
  Matrix.diagonal (weight27 (cartan s t))

private def roots248 (s t : Parameters) : ℝ :=
  (WallColour.roots.map fun r =>
    BundleLevel.evalRoot r (embedCartan s t) *
      BundleLevel.evalRoot r (embedCartan s t)).sum

/-- Raw traces on the common Cartan, in the Hermitian-generator convention. -/
private theorem cartan_square (s t : Parameters) :
    (diagonal27 s t * diagonal27 s t).trace / 6 = roots248 s t / 60 := by
  unfold diagonal27 roots248
  rw [BundleFrame.Level.actual_trace, BundleFrame.Level.e8_normalization]
  have h := BundleLevel.root_trace (embedCartan s t) (embedCartan s t)
  rw [← BundleLevel.trace_normalization] at h
  linarith only [h]

/-- The two Cartan restrictions identify the trace of each representation
independently. Conjugacy is needed only for one element at a time. -/
theorem normalized_traces_equal
    {G L : Type*} [Group G] [AddCommGroup L] [Module ℝ L] [MulAction G L]
    (cartanElement : Parameters → Parameters → L)
    (intoCartan : ∀ x : L, ∃ (g : G) (s t : Parameters), g • x = cartanElement s t)
    (trace27 trace248 : L →ₗ[ℝ] L →ₗ[ℝ] ℝ)
    (sym27 : ∀ x y, trace27 x y = trace27 y x)
    (sym248 : ∀ x y, trace248 x y = trace248 y x)
    (inv27 : ∀ (g : G) (x : L), trace27 (g • x) (g • x) = trace27 x x)
    (inv248 : ∀ (g : G) (x : L), trace248 (g • x) (g • x) = trace248 x x)
    (weights : ∀ s t, trace27 (cartanElement s t) (cartanElement s t) =
      (Matrix.diagonal (weight27 (cartan s t)) *
       Matrix.diagonal (weight27 (cartan s t))).trace)
    (roots : ∀ s t, trace248 (cartanElement s t) (cartanElement s t) =
      (WallColour.roots.map fun r =>
        BundleLevel.evalRoot r (embedCartan s t) *
          BundleLevel.evalRoot r (embedCartan s t)).sum)
    (x y : L) : trace27 x y / 6 = trace248 x y / 60 := by
  have squares (v : L) : trace27 v v / 6 = trace248 v v / 60 := by
    obtain ⟨g, s, t, h⟩ := intoCartan v
    rw [← inv27 g v, ← inv248 g v, h, weights, roots]
    exact cartan_square s t
  have hsum := squares (x + y)
  simp only [map_add, LinearMap.add_apply] at hsum
  linarith only [hsum, squares x, squares y, sym27 x y, sym248 x y]

#print axioms normalized_traces_equal

end WallInvariantForms
