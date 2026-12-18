module
public import OM5.BundleDeterminantLift

/-! Uniqueness of the integral Chern polynomial on the common-determinant
lift. Common-line invariance removes the freedom to add a determinant
square invisible on all three special unitary factors. -/
@[expose] public section
namespace OM5.BundleChernLevel
open Finset

structure Coefficients where
  determinant : ℤ
  second : Fin 3→ℤ

def polynomial (w : Coefficients) (d : ℤ) (s : Fin 3→ℤ) :=
  w.determinant*d^2+∑i,w.second i*s i

def invariant (w : Coefficients) : Prop := ∀ d : ℤ,∀ s : Fin 3→ℤ,∀ t : ℤ,
  polynomial w (d+3*t) (fun i=>s i+2*d*t+3*t^2)=polynomial w d s

theorem common_line_iff (w : Coefficients) :
    invariant w ↔ 3*w.determinant+(∑i,w.second i)=0 := by
  have variation (d : ℤ) (s : Fin 3→ℤ) (t : ℤ) :
      polynomial w (d+3*t) (fun i=>s i+2*d*t+3*t^2)-polynomial w d s=
        (3*w.determinant+∑i,w.second i)*(2*d*t+3*t^2) := by
    simp [polynomial,Fin.sum_univ_succ];ring
  constructor
  · intro h
    have v := variation 0 (fun _=>0) 1
    rw [h] at v
    linarith
  · intro cond d s t
    have h := variation d s t
    rw [cond,zero_mul] at h
    exact sub_eq_zero.mp h

def basic : Coefficients := ⟨1,fun _=> -1⟩
def test (k : Fin 3) (i : Fin 3) : ℤ := if k=i then 1 else 0

/-- Unit charge in each special unitary factor, with the sign of the
Hermitian basic form, and invariance under simultaneous tensoring. -/
theorem unique_basic (w : Coefficients) :
    (invariant w ∧ ∀i,polynomial w 0 (test i)= -1) ↔ w=basic := by
  have one (i : Fin 3) : polynomial w 0 (test i)=w.second i := by simp [polynomial,test,mul_ite]
  simp_rw [one]
  constructor
  · rintro ⟨invar,charge⟩
    have v := (common_line_iff w).mp invar
    simp [charge] at v
    have d : w.determinant=1 := by omega
    cases w
    congr
    exact funext charge
  · rintro rfl
    exact ⟨(common_line_iff basic).mpr (by decide),fun _=>rfl⟩

/-- All degree-four Chern monomials on the three rank-three bundles have
the form c1_i*c1_j or c2_i. On equal determinants the first family
reduces to a multiple of d², for arbitrary integral coefficients. -/
theorem reduction (q : Fin 3→Fin 3→ℤ) (r c₁ c₂ : Fin 3→ℤ) (d : ℤ) (hd : ∀i,c₁ i=d) :
    (∑i,∑j,q i j*c₁ i*c₁ j)+(∑i,r i*c₂ i)=
      polynomial ⟨∑i,∑j,q i j,r⟩ d c₂ := by
  simp [polynomial,hd,Fin.sum_univ_succ];ring

end OM5.BundleChernLevel
