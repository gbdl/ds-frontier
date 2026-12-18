module

public import OM5.AdmissibleProfiles
public import Mathlib.Analysis.Calculus.Deriv.Pow
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Calculus.Deriv.Add
public import Mathlib.LinearAlgebra.BilinearForm.Basic

/-! A relative boundary gauge Chern--Simons period on a fixed local branch.
Use the Hermitian convention F=dA−i A∧A. At a background connection the
three coefficients come from the integrated trace pairings with F₀, D₀ and
−i times the triple wedge. Symmetry of the second pairing uses Stokes on
the closed cycle, cyclicity of the third uses the trace. -/

@[expose] public noncomputable section
namespace OM5.WallPeriod

variable {E : Type*} [AddCommGroup E] [Module ℝ E]

structure Pairings (E : Type*) [AddCommGroup E] [Module ℝ E] where
  flux : E →ₗ[ℝ] ℝ
  covariant : LinearMap.BilinForm ℝ E
  triple : E →ₗ[ℝ] E →ₗ[ℝ] E →ₗ[ℝ] ℝ
  stokes : covariant.IsSymm
  cyclic : ∀ a b c, triple a b c = triple b c a

variable (T : Pairings E)

/-- The gauge contribution to the change in the C₃ period (before division
by q), at fixed metric, using g_b=q/(16π²). -/
def shift (g : ℝ) (a : E) : ℝ :=
  g * (2*T.flux a + T.covariant a a + (2/3)*T.triple a a a)

/-- The linear pairing with the curvature at the deformed connection. -/
def curvature (a v : E) : ℝ := T.flux v + T.covariant v a + T.triple v a a

/-- Exact cubic dependence for a finite change of any allowed wall mode. -/
theorem transgression (g : ℝ) (a v : E) (t : ℝ) :
    shift T g (a + t • v) = shift T g a +
      g * (2 * curvature T a v * t +
        (T.covariant v v + 2*T.triple a v v)*t^2 + (2/3)*T.triple v v v*t^3) := by
  unfold shift curvature
  simp only [map_add, map_smul, LinearMap.add_apply, LinearMap.smul_apply, smul_eq_mul]
  rw [T.stokes.eq a v, T.cyclic a a v, T.cyclic a v a, T.cyclic v a v, ← T.cyclic a v v]
  ring

theorem first_variation (g : ℝ) (a v : E) :
    HasDerivAt (fun t : ℝ => shift T g (a + t • v)) (2*g*curvature T a v) 0 := by
  simp_rw [transgression T]
  let b := T.covariant v v + 2*T.triple a v v
  let c := (2/3)*T.triple v v v
  have h1 := (hasDerivAt_id' (0:ℝ)).const_mul (2*curvature T a v)
  have h2 := ((hasDerivAt_id' (0:ℝ)).fun_pow 2).const_mul b
  have h3 := ((hasDerivAt_id' (0:ℝ)).fun_pow 3).const_mul c
  have h : HasDerivAt (fun t : ℝ => 2*curvature T a v*t+b*t^2+c*t^3) (2*curvature T a v) 0 := by
    convert HasDerivAt.add (HasDerivAt.add h1 h2) h3 using 1
    simp
  rw [show 2*g*curvature T a v = g*(2*curvature T a v) by ring]
  exact (h.const_mul g).const_add (shift T g a)

end OM5.WallPeriod
