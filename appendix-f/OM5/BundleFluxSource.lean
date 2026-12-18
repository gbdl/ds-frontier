module
public import OM5.BundleFluxCaps
public import Mathlib.LinearAlgebra.Projectivization.Basic
public import Mathlib.Geometry.Convex.ConvexSpace.Defs

/-! Restriction of product angular link data to the projective equator times
the longitudinal source circle. On a triangulated product every angular
three-simplex is a simplicial degeneracy. -/
@[expose] public noncomputable section
namespace OM5.BundleFluxSource
open BundleFlux Convexity
abbrev Three := Fin 3→ℝ
abbrev Five := Fin 5→ℝ

/-- The three varying normal directions on the source intersection are u,v,z.
The x,y normal directions are frozen. -/
def normalInclusion : Three →ₗ[ℝ] Five where
  toFun n := ![0,0,n 0,n 1,n 2]
  map_add' n m := by funext i;fin_cases i <;> simp
  map_smul' a n := by funext i;fin_cases i <;> simp

theorem normal_injective : Function.Injective normalInclusion := by
  intro n m e
  funext i
  fin_cases i
  · exact congrFun e 2
  · exact congrFun e 3
  · exact congrFun e 4

/-- This is the transverse variation of the actual affine sweep relative
to its central source circle. The σ difference drops out identically. -/
theorem transverse_difference (u v s ds : ℝ) (n : Three) :
    transverse (embed (1/4) (1/4) ![u+n 0,v+n 1,s+ds,1/4+n 2])-
    transverse (embed (1/4) (1/4) ![u,v,s,1/4])=normalInclusion n := by
  funext i;fin_cases i <;> simp [transverse,embed,normalInclusion]

abbrev RP2 := Projectivization ℝ Three
abbrev RP4 := Projectivization ℝ Five
def equator : RP2→RP4 := Projectivization.map normalInclusion normal_injective

theorem equator_injective : Function.Injective equator := Projectivization.map_injective normalInclusion normal_injective
theorem angular_direction (n : Three) (hn : n≠0) :
    equator (Projectivization.mk ℝ n hn)=Projectivization.mk ℝ (normalInclusion n)
      (normalInclusion.map_zero ▸ normal_injective.ne hn) := rfl

/-- A simplex is specified by barycentric weights on its vertices. -/
abbrev Triangle := StdSimplex ℝ (Fin 3)
abbrev Tetrahedron := StdSimplex ℝ (Fin 4)

/-- On the three tetrahedra subdividing a triangular prism, projection
to the triangle repeats the respective vertex 0, 1, or 2. -/
def collapse (i : Fin 3) : Fin 4→Fin 3 :=
  (![![0,0,1,2],![0,1,1,2],![0,1,2,2]] : Fin 3→Fin 4→Fin 3) i

def longitudinal (i : Fin 3) (t : Tetrahedron) : UnitAddCircle :=
  ((∑ j : Fin 4, if (i:ℕ)<j.val then t.weights j else 0 : ℝ):UnitAddCircle)

def prism (T : Triangle→RP2) (i : Fin 3) (t : Tetrahedron) : RP2×UnitAddCircle :=
  (T (t.map (collapse i)),longitudinal i t)

def angular (p : RP2×UnitAddCircle) := equator p.1

theorem projected_tetrahedron (T : Triangle→RP2) (i : Fin 3) :
    angular ∘ prism T i=(equator ∘ T) ∘ StdSimplex.map (collapse i) := rfl

/-- Quotient by normalized singular degeneracies, for a three-cochain
representative of the product angular character. Coefficients may be twisted
on the link: arbitrary signs are harmless because every term is zero. -/
def Normalized {G : Type*} [Zero G] (H : (Tetrahedron→RP4)→G) :=
  ∀ (T : Triangle→RP4) (i : Fin 3), H (T ∘ StdSimplex.map (collapse i))=0

theorem product_link_period {G : Type*} [AddCommGroup G] (H : (Tetrahedron→RP4)→G)
    (h : Normalized H) {I : Type*} [Fintype I] (T : I→Triangle→RP2) (weights : I→Fin 3→ℤ) :
    (∑ k,∑ i,weights k i • H (angular ∘ prism (T k) i))=0 := by
  simp [projected_tetrahedron,h _ _]

end OM5.BundleFluxSource
