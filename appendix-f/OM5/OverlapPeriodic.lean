module

public import Mathlib.MeasureTheory.Integral.DivergenceTheorem
public import Mathlib.Analysis.Calculus.FDeriv.Pow
public import Mathlib.Tactic.Linarith

/-! # Green's formula on a periodic rectangular cover

The divergence theorem identifies the boundary term. Matching the normal flux on each pair
of opposite faces makes it vanish. The dimension can be set to five for the transverse cover.
-/

@[expose] public section

namespace OM5.Overlap

open MeasureTheory Set

/-- Integration by parts on a rectangle in any positive dimension. Here `f` is the test function
and `g` is the flux (for `eq:warp-gradient-estimate` take `f = w ψ²` and `g = ∇h`). The last geometric condition
matches the two traces of the normal test flux on each opposite pair of faces. -/
theorem periodic_green {n : ℕ} {a b : Fin (n + 1) → ℝ} (hab : a ≤ b)
    (f : (Fin (n + 1) → ℝ) → ℝ) (g : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℝ)
    (df : (Fin (n + 1) → ℝ) → (Fin (n + 1) → ℝ) →L[ℝ] ℝ)
    (dg : Fin (n + 1) → (Fin (n + 1) → ℝ) → (Fin (n + 1) → ℝ) →L[ℝ] ℝ)
    (hf : ∀ x, HasFDerivAt f (df x) x) (hg : ∀ i x, HasFDerivAt (g i) (dg i x) x)
    (hgrad : IntegrableOn (fun x => ∑ i, g i x * df x (Pi.single i 1)) (Icc a b))
    (hdiv : IntegrableOn (fun x => f x * ∑ i, dg i x (Pi.single i 1)) (Icc a b))
    (hfaces : ∀ (i : Fin (n + 1)) (y : Fin n → ℝ),
      f (i.insertNth (b i) y) * g i (i.insertNth (b i) y) =
      f (i.insertNth (a i) y) * g i (i.insertNth (a i) y)) :
    (∫ x in Icc a b, ∑ i, g i x * df x (Pi.single i 1)) =
      -(∫ x in Icc a b, f x * ∑ i, dg i x (Pi.single i 1)) := by
  let F := fun i x => f x * g i x
  let dF := fun i x => f x • dg i x + g i x • df x
  have hd (i x) : HasFDerivAt (F i) (dF i x) x := (hf x).mul (hg i x)
  have heq (x) : (∑ i, dF i x (Pi.single i 1)) =
      f x * (∑ i, dg i x (Pi.single i 1)) + ∑ i, g i x * df x (Pi.single i 1) := by
    simp only [dF, add_apply, smul_apply, smul_eq_mul,
      Finset.sum_add_distrib, Finset.mul_sum]
  have hi : IntegrableOn (fun x => ∑ i, dF i x (Pi.single i 1)) (Icc a b) := by
    simp_rw [heq]
    simpa only [Pi.add_def] using hdiv.add hgrad
  have h := integral_divergence_of_hasFDerivAt_off_countable' a b hab F dF ∅ countable_empty
    (fun i x _ => (hd i x).continuousAt.continuousWithinAt) (fun x _ i => hd i x) hi
  simp only [F, hfaces, sub_self, Finset.sum_const_zero, heq, integral_add hdiv hgrad] at h
  linarith

/-- The warp-overlap test `w ψ²`. All derivatives are in covering coordinates. With
`g` the contravariant components of `∇h`, the sum on the right is its divergence. This
establishes the weak identity from derivatives and periodic face data. -/
theorem periodic_poisson_test {n : ℕ} {a b : Fin (n + 1) → ℝ} (hab : a ≤ b)
    (w ψ : (Fin (n + 1) → ℝ) → ℝ) (g : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℝ)
    (dw dψ : (Fin (n + 1) → ℝ) → (Fin (n + 1) → ℝ) →L[ℝ] ℝ)
    (dg : Fin (n + 1) → (Fin (n + 1) → ℝ) → (Fin (n + 1) → ℝ) →L[ℝ] ℝ)
    (hw : ∀ x, HasFDerivAt w (dw x) x) (hψ : ∀ x, HasFDerivAt ψ (dψ x) x)
    (hg : ∀ i x, HasFDerivAt (g i) (dg i x) x)
    (hgrad : IntegrableOn (fun x => ∑ i, g i x * ((ψ x) ^ 2 * dw x (Pi.single i 1) +
        2 * w x * ψ x * dψ x (Pi.single i 1))) (Icc a b))
    (hdiv : IntegrableOn (fun x => w x * (ψ x) ^ 2 * ∑ i, dg i x (Pi.single i 1)) (Icc a b))
    (hfaces : ∀ (i : Fin (n + 1)) (y : Fin n → ℝ),
      (fun x => w x * (ψ x) ^ 2 * g i x) (i.insertNth (b i) y) =
      (fun x => w x * (ψ x) ^ 2 * g i x) (i.insertNth (a i) y)) :
    (∫ x in Icc a b, ∑ i, g i x * ((ψ x) ^ 2 * dw x (Pi.single i 1) +
        2 * w x * ψ x * dψ x (Pi.single i 1))) =
      -(∫ x in Icc a b, w x * (ψ x) ^ 2 * ∑ i, dg i x (Pi.single i 1)) := by
  let df := fun x => w x • ((2 * ψ x) • dψ x) + (ψ x) ^ 2 • dw x
  have hf (x) : HasFDerivAt (fun y => w y * (ψ y) ^ 2) (df x) x := by
    simpa only [df, Nat.reduceSub, pow_one, nsmul_eq_mul, Nat.cast_ofNat, Pi.mul_def] using
      (hw x).mul ((hψ x).pow 2)
  have hcoord (x) (i : Fin (n + 1)) : df x (Pi.single i 1) =
      (ψ x) ^ 2 * dw x (Pi.single i 1) + 2 * w x * ψ x * dψ x (Pi.single i 1) := by
    simp only [df, add_apply, smul_apply, smul_eq_mul]
    ring
  have hint : IntegrableOn (fun x => ∑ i, g i x * df x (Pi.single i 1)) (Icc a b) := by
    simpa only [hcoord] using hgrad
  simpa only [hcoord] using periodic_green hab (fun x => w x * (ψ x) ^ 2) g df dg hf hg hint hdiv hfaces

end OM5.Overlap
