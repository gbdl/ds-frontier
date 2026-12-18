module

public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.Topology.Algebra.InfiniteSum.Real

/-! # The half-shifted winding lattice of `eq:images`

The index order is u, v, t, s, z. The third displacement includes both the
twist and the continuously variable shear.
-/

@[expose] public section

namespace OM5.Casimir

abbrev Index := ℤ × ℤ × ℤ × ℤ × ℤ

noncomputable def halfShift (n : ℤ) : ℝ := n + 1 / 2

noncomputable def lengthSq (U V F W Z dw : ℝ) (j : Index) : ℝ :=
  let (u,v,t,s,z) := j
  (U * halfShift u) ^ 2 + (V * halfShift v) ^ 2 +
    (F * (halfShift t - 5 / 6 * halfShift s) + dw * W * halfShift s) ^ 2 +
    (W * halfShift s) ^ 2 + (Z * halfShift z) ^ 2

noncomputable def term (U V F W Z dw : ℝ) (j : Index) : ℝ :=
  (Real.sqrt (lengthSq U V F W Z dw j) ^ 11)⁻¹

noncomputable def latticeSum (U V F W Z dw : ℝ) : ℝ :=
  ∑' j : Index, term U V F W Z dw j

theorem lengthSq_nonneg (U V F W Z dw : ℝ) (j : Index) : 0 ≤ lengthSq U V F W Z dw j := by
  obtain ⟨u,v,t,s,z⟩ := j
  dsimp [lengthSq]
  positivity

theorem term_nonneg (U V F W Z dw : ℝ) (j : Index) : 0 ≤ term U V F W Z dw j := by
  unfold term
  positivity

end OM5.Casimir
