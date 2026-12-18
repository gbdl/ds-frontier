module

public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.Tactic

/-! Exact consequences of the numerical inputs in Appendix C.
Energies are in ppm of the local Casimir magnitude at one fixed mean field.
The decimal constants in these definitions are rational numbers in ℝ. -/

@[expose] public section

namespace OM5.Estimates

noncomputable section

/-- EFT susceptibility assigned to the shorter waves, before `eq:eftshortenergy`. -/
def susceptibility : ℝ := 1.80 / 0.83
def shortBulkForce : ℝ := 5.806 + 0.20
def shortWallForce : ℝ := 0.529 + 0.07

/-- `eq:eftshortwavedisplacements`, including the 34% allowance in the displacements. -/
theorem short_displacements :
    1.34 * (shortBulkForce / 2 + 0.174 * 6.70 + 0.028 * 1.60 + 0.014 * 0.85) / 0.90
      < 6.30 ∧ (6.30 : ℝ) < 7.00 ∧
    1.34 * (shortWallForce / 2 + 0.0035 * 6.70 + 0.037 * 1.60 + 0.014 * 7.00) / 0.845
      < 0.762 ∧ (0.762 : ℝ) < 0.85 := by
  norm_num [shortBulkForce, shortWallForce]

def shortEnergy : ℝ := susceptibility * (shortBulkForce ^ 2 + shortWallForce ^ 2) / 4

/-- Exact value of the `eq:eftshortenergy` expression with the paper's printed inputs. -/
theorem short_energy_exact : shortEnergy = (327877533 : ℝ) / 16600000 := by
  norm_num [shortEnergy, susceptibility, shortBulkForce, shortWallForce]

/-- The upper endpoint in `eq:eftshortenergy` rounds outwards. -/
theorem short_energy_enclosure : 19.75 < shortEnergy ∧ shortEnergy < 19.76 := by
  rw [short_energy_exact]
  norm_num

/-- Squared row lengths in `eq:eftlongshort`. -/
def bulkRowSq : ℝ := (0.120 + 0.170) ^ 2 + (0.0044 + 0.071) ^ 2
def wallRowSq : ℝ := (0.0153 + 0.071) ^ 2 + (0.059 + 0.057) ^ 2

def bulkCost : ℝ := 0.936 - 0.133
def wallCost : ℝ := 0.847 - 0.094
def warpCost : ℝ := 1.484 - 0.133
def bulkWallMix : ℝ := 0.014 + 0.070

/-- Conservative diagonal and mixed coefficients after eliminating short waves `eq:eftreducedcosts`.
The last component bounds the magnitude of the remaining warp curvature coefficient. -/
theorem reduced_coefficients :
    0.608 ≤ bulkCost - susceptibility * bulkRowSq ∧
    0.707 ≤ wallCost - susceptibility * wallRowSq ∧
    bulkWallMix + susceptibility * Real.sqrt bulkRowSq * Real.sqrt wallRowSq ≤ 0.178 ∧
    1.156 ≤ warpCost - susceptibility * bulkRowSq := by
  have hb : Real.sqrt bulkRowSq ≤ 0.29965 := by
    rw [Real.sqrt_le_iff]
    norm_num [bulkRowSq]
  have hw : Real.sqrt wallRowSq ≤ 0.14459 := by
    rw [Real.sqrt_le_iff]
    norm_num [wallRowSq]
  refine ⟨by norm_num [bulkCost, susceptibility, bulkRowSq],
    by norm_num [wallCost, susceptibility, wallRowSq], ?_,
    by norm_num [warpCost, susceptibility, bulkRowSq]⟩
  calc
    _ ≤ bulkWallMix + susceptibility * 0.29965 * 0.14459 := by
      have : 0 ≤ susceptibility := by norm_num [susceptibility]
      gcongr
    _ ≤ _ := by norm_num [bulkWallMix, susceptibility]

/-- `eq:eftreducedpositive`. The input is the estimate on a displacement, with s and r its
nonnegative bulk and wall sizes. No numerical eigensolver is used. -/
theorem physical_stiffness {s r cost : ℝ} (hs : 0 ≤ s) (hr : 0 ≤ r)
    (hcost : (bulkCost - susceptibility * bulkRowSq) * s ^ 2 +
      (wallCost - susceptibility * wallRowSq) * r ^ 2 -
      2 * (bulkWallMix + susceptibility * Real.sqrt bulkRowSq * Real.sqrt wallRowSq) *
        s * r ≤ cost) :
    0.47 * (s ^ 2 + r ^ 2) ≤ cost := by
  obtain ⟨hb, hw, hm, _⟩ := reduced_coefficients
  calc
    _ ≤ 0.608 * s ^ 2 + 0.707 * r ^ 2 - 2 * 0.178 * s * r := by
      nlinarith only [sq_nonneg (138 * s - 178 * r), sq_nonneg r]
    _ ≤ _ := by
      apply le_trans _ hcost
      gcongr

/-- Long-wave drives in `eq:eftlongforces`. -/
def bulkDrive : ℝ := 0.20 + 4.674 + 2 * (0.290 * 7.00 + 0.0754 * 0.85)
def wallDrive : ℝ := 0.07 + 1.165 + 2 * (0.014 * 6.70 + 0.0153 * 7.00 + 0.059 * 0.85)

/-- Interior margins used in `eq:eftlongdisplacements`, with bulk and warp in the same ball. -/
theorem long_displacements :
    (bulkDrive + 2 * bulkWallMix * 1.60) / (2 * bulkCost) < 5.82 ∧
    (5.82 : ℝ) < 6.70 ∧ wallDrive / (2 * 0.847) < 1.03 ∧ (1.03 : ℝ) < 1.60 := by
  norm_num [bulkDrive, wallDrive, bulkWallMix, bulkCost]

/-- At a stationary point the restoring force bounds the actual displacement.
The proof allows a zero displacement. -/
theorem radius_at_zero {r q drive : ℝ} (hr : 0 ≤ r) (hq : 0 < q) (hd : 0 ≤ drive)
    (hforce : 2 * q * r ^ 2 - drive * r ≤ 0) : r ≤ drive / (2 * q) := by
  rw [le_div_iff₀ (by positivity : 0 < 2 * q)]
  by_contra! h
  have hp : 0 < r := lt_of_le_of_ne hr (fun he => by simp [← he] at h; linarith)
  nlinarith only [hforce, mul_pos hp (sub_pos.mpr h)]

/-- Cost minus drive for any step, by completing the square. -/
theorem quadratic_drop (j s : ℝ) {q : ℝ} (hq : 0 < q) :
    -(j ^ 2 / (4 * q)) ≤ q * s ^ 2 - j * s := by
  rw [← neg_div, div_le_iff₀ (by positivity : 0 < 4 * q)]
  nlinarith only [sq_nonneg (2 * q * s - j)]

def longFall : ℝ := bulkDrive ^ 2 / (4 * bulkCost) + wallDrive ^ 2 / (4 * 0.847)
def longRise : ℝ := bulkDrive ^ 2 / (4 * warpCost)

/-- Exact evaluation of the two different sides of `eq:eftlongenergy`. -/
theorem long_endpoints : longFall < 26.46 ∧ longRise < 15.20 := by
  norm_num [longFall, longRise, bulkDrive, wallDrive, bulkCost, warpCost]

/-- Derive the 27 ppm bound from the separate Taylor inequalities and the
warp/profile energy comparison `eq:eftwarpcomparison`. All energies refer to the same mean fields. -/
theorem long_energy {s r p matched dropTrial riseTrial relaxed : ℝ}
    (hdrop : bulkCost * s ^ 2 - bulkDrive * s + (0.847 * r ^ 2 - wallDrive * r)
      ≤ dropTrial - matched)
    (hrise : riseTrial - matched ≤ bulkDrive * p - warpCost * p ^ 2)
    (hlower : dropTrial ≤ relaxed) (hupper : relaxed ≤ riseTrial) :
    |relaxed - matched| ≤ 27 := by
  have hb := quadratic_drop bulkDrive s (q := bulkCost) (by norm_num [bulkCost])
  have hw := quadratic_drop wallDrive r (q := 0.847) (by norm_num)
  have hp := quadratic_drop bulkDrive p (q := warpCost) (by norm_num [warpCost])
  obtain ⟨hfall, hraise⟩ := long_endpoints
  unfold longFall at hfall
  unfold longRise at hraise
  exact abs_le.mpr ⟨by linarith, by linarith⟩

/-- The eight absolute allowances for the matched fields in Table 3. -/
def matchedCaps : Fin 8 → ℝ := ![0.30, 25, 4, 90, 23, 69, 11, 1]

theorem matched_from_rows (terms : Fin 8 → ℝ) (hh : ∀ i, |terms i| ≤ matchedCaps i) :
    |∑ i, terms i| ≤ 223.30 := by
  calc
    _ ≤ ∑ i, |terms i| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ i, matchedCaps i := Finset.sum_le_sum (fun i _ => hh i)
    _ = _ := by norm_num [matchedCaps, Fin.sum_univ_succ]

/-- `eq:eftappendixsum`. Signed increments may have either sign. The first input is
the matched-profile total of Table 3, independent of the long-wave comparison. -/
theorem relaxation_budget {matched short long low remaining : ℝ}
    (hm : |matched| ≤ 223.30) (hs : |short| ≤ shortEnergy)
    (hl : |long| ≤ 27) (hi : |low| ≤ 7) (hr : |remaining| ≤ 1.50) :
    |matched + short + long + low + remaining| < 279 := by
  have hout := short_energy_enclosure.2
  calc
    _ ≤ |matched| + |short| + |long| + |low| + |remaining| := by
      calc
        _ ≤ |matched + short + long + low| + |remaining| := abs_add_le ..
        _ ≤ _ := by
          linarith [abs_add_le (matched + short + long) low,
            abs_add_le (matched + short) long, abs_add_le matched short]
    _ < 279 := by linarith

end
end OM5.Estimates
