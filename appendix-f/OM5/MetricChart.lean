module

public import Mathlib.Analysis.SpecialFunctions.Exp
public import Mathlib.LinearAlgebra.Matrix.Notation

/-! # Rational coordinates for the homogeneous comparison

Rows are the seven logarithmic lengths followed by the three shear increments.
The first column multiplies the soft-axis displacement. The last nine multiply
the coordinates of the transverse Euclidean ball. The integers below define the
chart exactly. Its orientation was obtained from the finite reference Hessian
with `n₁ = 0`, `g_eff = 79968` in units of the fixed Casimir magnitude.
-/

@[expose] public section
namespace OM5.MetricChart

/-- Numerators of the coordinate change. The denominator is 10¹². -/
def numerator : Fin 10 → Fin 10 → ℤ := ![
  ![778069083327, -249474912757, 34104231355, -261710395979, -41665759950, -64197136618, 3280014, -4450058, -3081735, -2235737086],
  ![253298922924, 889669635512, -123702573367, 182087167532, 17004471046, -52269795396, 3428977, -4450400, -2946871, -2235669727],
  ![269174040565, 198279589770, -205232061809, -80094941921, -136741845871, 274806113109, 4296712, -5578219, -3686727, 2234746838],
  ![205514467739, 281512151249, 610155330774, 19930100481, 13095551702, 28900164839, -6706835, 8788729, 5874897, 2236475631],
  ![172586144894, 58790700563, -171482900109, 34902596208, -130137929073, -218338661477, -453141, 629024, 439265, 4470354346],
  ![375577374016, -430424363509, -9425668846, 500125922023, 22712359897, 46480145123, -1131772, 1694649, 1278788, -956637],
  ![211926420136, 42660751107, -152026641974, -89133642077, 359357500819, 16538414524, 6827247, -8922767, -5947099, 2234384191],
  ![-234451, -93999, 328438, -48661, -84925, 19967, 9988926303, 14287020453, -10020307658, -156],
  ![-8829992, -4163208, 15193408, -3172906, -4207773, -2960710, 14319894634, 349550496, 14114969277, -12591],
  ![384370869, 180755125, -576035143, -186566673, 160106707, 68394161, -10442151284, 14146255954, 9771227939, -703753]]

noncomputable def basis (r j : Fin 10) : ℝ := (numerator r j : ℝ) / 10^12

noncomputable def referenceLengths : Fin 7 → ℝ :=
  ![1681871, 8275.79, 185.290139, 122.606849, 1243.45366, 93.222734, 196.476972]

noncomputable def referenceShears : Fin 3 → ℝ := ![0.00000016234, 0.00000995035, -0.000604075]

noncomputable def displacement (c : ℝ) (t : Fin 9 → ℝ) (r : Fin 10) : ℝ :=
  basis r 0 * c + ∑ j : Fin 9, basis r j.succ * t j

noncomputable def lengths (c : ℝ) (t : Fin 9 → ℝ) (i : Fin 7) : ℝ :=
  referenceLengths i * Real.exp (displacement c t (i.castLE (by decide)))

noncomputable def shears (c : ℝ) (t : Fin 9 → ℝ) (i : Fin 3) : ℝ :=
  referenceShears i + displacement c t (i.natAdd 7)

/-- The chart's closed metric cylinder. -/
def InCylinder (c : ℝ) (t : Fin 9 → ℝ) : Prop :=
  -0.13 ≤ c ∧ c ≤ 0.18 ∧ ∑ i, (t i)^2 ≤ 0.050^2

end OM5.MetricChart
