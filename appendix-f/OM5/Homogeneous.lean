module

public import OM5.Winding
public import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
public import Mathlib.Tactic

/-! # The homogeneous potential in the fixed twist-four flux sector

Lengths are proper covering periods in eleven-dimensional Planck units. The reference
volume is the *quotient* volume used to define the four-dimensional Planck mass.
Both the energy and the positive Casimir magnitude below include the same Weyl factor.
-/

@[expose] public section

namespace OM5.Homogeneous

noncomputable section

structure Lengths where
  X : ℝ
  Y : ℝ
  U : ℝ
  V : ℝ
  F : ℝ
  W : ℝ
  Z : ℝ

structure Shears where
  dx : ℝ
  dy : ℝ
  dw : ℝ

structure Lengths.Positive (L : Lengths) : Prop where
  x : 0 < L.X
  y : 0 < L.Y
  u : 0 < L.U
  v : 0 < L.V
  f : 0 < L.F
  w : 0 < L.W
  z : 0 < L.Z

def volume (L : Lengths) : ℝ := L.X * L.Y * L.U * L.V * L.F * L.W * L.Z / 16
def weyl (refVol : ℝ) (L : Lengths) : ℝ := refVol / volume L
def charge : ℝ := (2 * Real.pi) ^ 3

theorem charge_pos : 0 < charge := by unfold charge; positivity

theorem weyl_pos {refVol : ℝ} (hr : 0 < refVol) {L : Lengths} (h : L.Positive) :
    0 < weyl refVol L := by
  obtain ⟨_, _, _, _, _, _, _⟩ := h
  unfold weyl volume
  positivity

def witnessLengths : Lengths :=
  ⟨1681871, 8275.79, 185.290139, 122.606849, 1243.45366, 93.222734, 196.476972⟩

def zeroShears : Shears := ⟨0,0,0⟩

theorem witness_positive : witnessLengths.Positive := by
  constructor <;> norm_num [witnessLengths]

/-- Evaluating the coefficient in `eq:CasDensityDerivation`, including κ₁₁²=(2π)⁸/2. -/
theorem casimir_prefactor :
    256 * ((2 * Real.pi) ^ 8 / 2) * Real.Gamma (11 / 2) /
      (2 * Real.pi ^ (11 / 2 : ℝ)) = 60480 * charge := by
  have h (n : ℕ) : Real.Gamma ((1 / 2 : ℝ) + (n + 1 : ℕ)) =
      ((1 / 2 : ℝ) + n) * Real.Gamma ((1 / 2 : ℝ) + n) := by
    rw [Nat.cast_add_one, ← add_assoc, Real.Gamma_add_one (by positivity)]
  have hg : Real.Gamma (11 / 2) = (945 / 32) * Real.sqrt Real.pi := by
    convert! h 4 using 1
    · norm_num
    · rw [h 3, h 2, h 1, h 0]
      norm_num [Real.Gamma_one_half_eq]
      ring
  have hpow : Real.pi ^ (11 / 2 : ℝ) = Real.pi ^ (5 : ℕ) * Real.sqrt Real.pi := by
    rw [show (11 / 2 : ℝ) = 5 + 1 / 2 by norm_num, Real.rpow_add Real.pi_pos,
      ← Real.sqrt_eq_rpow]
    norm_num
  rw [hg, hpow, charge]
  field_simp [Real.pi_pos.ne', Real.sqrt_pos.2 Real.pi_pos |>.ne']
  ring

/-- Positive unsigned leading winding contribution in the inner potential, with all
signs of all five half-integer winding numbers represented in the lattice sum. -/
def innerCasimir (L : Lengths) (d : Shears) : ℝ :=
  60480 * charge * Casimir.latticeSum L.U L.V L.F L.W L.Z d.dw

def casimirScale (refVol : ℝ) (L : Lengths) (d : Shears) : ℝ :=
  weyl refVol L * innerCasimir L d

/-- The geometric twist, mean five-plane charge and relative four-form periods in §4.2 (`eq:all-six-fluxes`). -/
theorem fixed_flux_values :
    (4 : ℝ) * (-8) = -32 ∧
    (4 : ℝ) - (-4) * (20 / 3) / (-8) = 2 / 3 ∧
    (79968 : ℝ) + (-4) * (-4) / (-8) = 79966 := by norm_num

def twistScale (L : Lengths) : ℝ := 4 * L.F / (L.X * L.Y)
def chargeScale (L : Lengths) : ℝ := 8 * charge / (L.U * L.V * L.F * L.Z)
def fluxOne (L : Lengths) : ℝ := charge * (2 / 3) / (L.X * L.V * L.W * L.Z)
def fluxTwo (L : Lengths) : ℝ := charge * (2 / 3) / (L.Y * L.U * L.W * L.Z)
def fluxThree (L : Lengths) (b : ℝ) : ℝ :=
  charge * (79966 + 16 * b ^ 2) / (L.X * L.Y * L.F * L.Z)

def wallEnergy (L : Lengths) (b : ℝ) : ℝ :=
  2 * charge / L.Z * (1 / (3 * (L.X * L.U) ^ 2) + 16 * b ^ 2 / (L.X * L.Y) ^ 2)

/-- The six classical contributions to the inner energy in `eq:meanfluxsquares`. -/
def treeEnergy (L : Lengths) (d : Shears) (b : ℝ) : ℝ :=
  (twistScale L - chargeScale L) ^ 2 / 4 +
  chargeScale L ^ 2 * (d.dx ^ 2 + d.dy ^ 2 + d.dw ^ 2) / 4 +
  (fluxOne L - chargeScale L * d.dw * d.dx) ^ 2 / 4 +
  (fluxTwo L + chargeScale L * d.dw * d.dy) ^ 2 / 4 +
  (fluxThree L b - chargeScale L * d.dx * d.dy) ^ 2 / 4 + wallEnergy L b

/-- Equation `eq:meanfluxsquares` after `eq:reference-Einstein`, at g=79968, n₁=n₂=2/3, g_eff=79966. -/
def referenceEnergy (refVol : ℝ) (L : Lengths) (d : Shears) (b : ℝ) : ℝ :=
  weyl refVol L * (treeEnergy L d b - innerCasimir L d)

/-- `eq:meanfluxsquares` with the exact flux minimized. The discrepancy from b=0 includes
the induced flux, whose sign depends on the metric, as well as magnetic wall energy. -/
def wilsonFluxIncrement (L : Lengths) (b : ℝ) : ℝ :=
  charge * 16 * b ^ 2 / (L.X * L.Y * L.F * L.Z)

def wilsonWallGain (L : Lengths) (b : ℝ) : ℝ :=
  32 * charge * b ^ 2 / (L.Z * (L.X * L.Y) ^ 2)

theorem wilson_difference (v : ℝ) (L : Lengths) (d : Shears) (b : ℝ) :
    referenceEnergy v L d b - referenceEnergy v L d 0 = weyl v L *
      (wilsonWallGain L b + wilsonFluxIncrement L b *
        (2 * (fluxThree L 0 - chargeScale L * d.dx * d.dy) + wilsonFluxIncrement L b) / 4) := by
  unfold referenceEnergy treeEnergy wallEnergy wilsonWallGain wilsonFluxIncrement fluxThree
  simp only [div_eq_mul_inv, mul_inv_rev]
  ring

theorem wilson_even (v : ℝ) (L : Lengths) (d : Shears) (b : ℝ) :
    referenceEnergy v L d (-b) = referenceEnergy v L d b := by
  simp [referenceEnergy, treeEnergy, fluxThree, wallEnergy]

/-- Positivity of the flux-three residual is equivalent to the area-ratio
comparison used in the supplied endpoint calculation (the charge is positive). -/
theorem wilson_flux_sign {L : Lengths} (h : L.Positive) (d : Shears)
    (harea : d.dx * d.dy ≤ 79966 * L.U * L.V / (8 * L.X * L.Y)) :
    0 ≤ fluxThree L 0 - chargeScale L * d.dx * d.dy := by
  obtain ⟨hx, hy, hu, hv, hf, _, hz⟩ := h
  have hh := (le_div_iff₀ (by positivity : 0 < 8 * L.X * L.Y)).mp harea
  have hq := charge_pos
  unfold fluxThree chargeScale
  simp only [ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, mul_zero, add_zero]
  apply sub_nonneg.mpr
  field_simp [hx.ne', hy.ne', hu.ne', hv.ne', hf.ne', hz.ne']
  nlinarith only [hh]

theorem wilson_gain_lower {v : ℝ} (hv : 0 < v) {L : Lengths} (h : L.Positive)
    (d : Shears) (b : ℝ) (hsign : 0 ≤ fluxThree L 0 - chargeScale L * d.dx * d.dy) :
    weyl v L * wilsonWallGain L b ≤ referenceEnergy v L d b - referenceEnergy v L d 0 := by
  rw [wilson_difference]
  have hw := (weyl_pos hv h).le
  have hq := charge_pos
  obtain ⟨hx, hy, _, _, hf, _, hz⟩ := h
  have hi : 0 ≤ wilsonFluxIncrement L b := by unfold wilsonFluxIncrement; positivity
  apply mul_le_mul_of_nonneg_left _ hw
  exact le_add_of_nonneg_right (div_nonneg (mul_nonneg hi (add_nonneg
    (mul_nonneg (by norm_num : (0 : ℝ) ≤ 2) hsign) hi)) (by norm_num))

/-- Wall endpoints, §5.3. A validated bound for the Casimir magnitude on the
given geometry turns the 924 ppm wall estimate into a 114 ppm residual margin,
even under independent pointwise shifts of 405 ppm. -/
theorem wilson_endpoint {v : ℝ} (hv : 0 < v) {L : Lengths} (h : L.Positive)
    (d : Shears) {b : ℝ} (hb : |b| = 0.35)
    (harea : d.dx * d.dy ≤ 79966 * L.U * L.V / (8 * L.X * L.Y))
    (hcap : 924 * (innerCasimir L d / 1000000) ≤ wilsonWallGain L 0.35) :
    referenceEnergy v L d 0 + 405 * (casimirScale v L d / 1000000) +
      114 * (casimirScale v L d / 1000000) ≤
      referenceEnergy v L d b - 405 * (casimirScale v L d / 1000000) := by
  have hg := wilson_gain_lower hv h d b (wilson_flux_sign h d harea)
  have ha : wilsonWallGain L b = wilsonWallGain L 0.35 := by
    rw [← hb]; simp [wilsonWallGain]
  rw [ha] at hg
  have hw := mul_le_mul_of_nonneg_left hcap (weyl_pos hv h).le
  unfold casimirScale
  linarith

end
end OM5.Homogeneous
