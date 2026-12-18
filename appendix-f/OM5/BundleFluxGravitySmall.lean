module
public import OM5.BundleFluxGravity

/-! Explicit global orthonormal trivialization on the small wall mapping torus.
Its counter-rotating two-plane frame compensates the half-glide. -/
@[expose] public noncomputable section
namespace OM5.BundleFluxGravity
open Homogeneous ModeInventory Real

def J (v : Six) : Six := ![-v 0,-v 1,-v 2,-v 3,v 4,v 5]

def rot (s : ℝ) (v : Six) : Six :=
  let C:=cos (2*π*s)
  let S:=sin (2*π*s)
  ![C*v 0-S*v 1,S*v 0+C*v 1,C*v 2+S*v 3,-S*v 2+C*v 3,v 4,v 5]

theorem rot_isometry (s : ℝ) (v w : Six) :
    ∑i,rot s v i*rot s w i=∑i,v i*w i := by
  simp [rot,Fin.sum_univ_succ]
  linear_combination (v 0*w 0+v 1*w 1+v 2*w 2+v 3*w 3)*sin_sq_add_cos_sq (2*π*s)

theorem rot_inverse (s : ℝ) (v : Six) : rot (-s) (rot s v)=v := by
  have e : 2*π*(-s)= -(2*π*s) := by ring
  funext i; fin_cases i <;> simp [rot,e] <;>
    first | linear_combination v 0*sin_sq_add_cos_sq (2*π*s)
          | linear_combination v 1*sin_sq_add_cos_sq (2*π*s)
          | linear_combination v 2*sin_sq_add_cos_sq (2*π*s)
          | linear_combination v 3*sin_sq_add_cos_sq (2*π*s)

theorem rot_half (s : ℝ) (v : Six) : rot (s+1/2) (J v)=rot s v := by
  have e : 2*π*(s+1/2)=2*π*s+π := by ring
  unfold rot
  rw [e,cos_add_pi,sin_add_pi]
  funext i; fin_cases i <;> simp [J] <;> ring

theorem rot_periodic (s : ℝ) (v : Six) : rot (s+1) v=rot s v := by
  have j : J (J v)=v := by funext i;fin_cases i <;> simp [J]
  rw [show s+1=(s+1/2)+1/2 by ring,←j]
  exact (rot_half (s+1/2) (J v)).trans ((rot_half s v).trans (congrArg (rot s) j.symm))

theorem small_frame_change (L : Lengths) (a b c : ℝ) (v : Seven) :
    θ L a b c (1/4)
        (fun i=> deckTangent (![1,0,0,0,1,0,0] : Fin 7→ℤ) (tangent .a (tangent .b v)) i.castSucc)
      =J (θ L a b c (1/4) (fun i=>v i.castSucc)) := by
  funext i; fin_cases i <;> norm_num [θ,J,deckTangent,tangent] <;> ring <;> simp

theorem small_frame_descends (L : Lengths) (a b c s : ℝ) (v : Seven) :
    rot (s+1/2) (θ L a b c (1/4)
        (fun i=>deckTangent (![1,0,0,0,1,0,0] : Fin 7→ℤ) (tangent .a (tangent .b v)) i.castSucc))
      =rot s (θ L a b c (1/4) (fun i=>v i.castSucc)) := by
  rw [small_frame_change,rot_half]

def rotation (s : ℝ) : M6 := Matrix.of fun i j=>rot s (δ j) i

def dRotation (r : Three) (i : Fin 3) : M6 := Matrix.of fun k l=>
  deriv (fun t:ℝ=>rotation (Function.update r i (r i+t) 2) k l) 0

/-- Connection components in the descending coframe R θ. -/
def smallPotential (L : Lengths) (a b c : ℝ) (r : Three) (i : Fin 3) : M6 :=
  rotation (r 2)*cyclePotential L a b c (1/4) r i*rotation (-r 2)-
    dRotation r i*rotation (-r 2)

theorem small_spectators (L : Lengths) (a b c : ℝ) (r : Three) (i : Fin 3) (hi : i=0 ∨ i=1) :
    smallPotential L a b c r i=0 := by
  have e : dRotation r i=0 := by
    rcases hi with rfl|rfl <;> ext k l <;> simp [dRotation, Function.update_of_ne]
  rcases hi with rfl|rfl <;> simp [smallPotential,e,cyclePotential,single_leg]

theorem small_gravitational_density (L : Lengths) (a b c : ℝ) (r : Three) :
    csDensity (smallPotential L a b c) r=0 := by
  have u (r) := small_spectators L a b c r 0 (Or.inl rfl)
  have v (r) := small_spectators L a b c r 1 (Or.inr rfl)
  have d₀ : derivative (smallPotential L a b c) r 0 1=0 := by ext k l;simp [derivative,v]
  have d₁ : derivative (smallPotential L a b c) r 1 0=0 := by ext k l;simp [derivative,u]
  simp [csDensity,u,v,d₀,d₁]

theorem small_integral (L : Lengths) (a b c : ℝ) :
    (∫ u in (0:ℝ)..1, ∫ v in (0:ℝ)..1, ∫ σ in (0:ℝ)..1/2,
      csDensity (smallPotential L a b c) ![u,v,σ])=0 := by
  simp [small_gravitational_density]

end OM5.BundleFluxGravity
