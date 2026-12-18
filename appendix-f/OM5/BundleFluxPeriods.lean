module
public import OM5.BundleFluxDomains

/-! Integration over the two lower-z chambers. These integrals use the
local orientation of the lower sheet; on the Ω sheet both the orientation
and the four-form change sign. The two tests are separate from any source
excision data used to identify the small-chain boundary phase. -/
@[expose] public noncomputable section
namespace OM5.BundleFlux
open MeasureTheory Set

def coeffs (c p : ℝ) (other : Components) : Components := fun i j h=>
  if i && j then (if h then p else c) else other i j h

abbrev TransverseField := ModeInventory.Seven→AlternatingMap ℝ (Fin 5→ℝ) ℝ (Fin 4)

def density (c p : ℝ) (other : Components) (Y : TransverseField) (x y : ℝ) (r : Four) :=
  fourForm (coeffs c p other) (embed x y r) (fun j=>push (basisVector j)) +
    (Y (embed x y r)) (fun j=>transverse (push (basisVector j)))

theorem pulled_density (c p : ℝ) (other : Components) (Y : TransverseField) (x y : ℝ) (r : Four) :
    density c p other Y x y r=c+p := by
  simp [density,pullback,coeffs,jac_basis,transverse_zero]

/-- dudz conventions are fixed by the coordinate order (u,v,σ,z).
Each circle is covered by one unit interval before the two additional
identifications. The σ width is determined by unique_chamber. -/
def cellIntegral (sWidth zWidth : ℝ) (f : Four→ℝ) :=
  ∫u in (0:ℝ)..1, ∫v in (0:ℝ)..1, ∫s in (0:ℝ)..sWidth, ∫z in (0:ℝ)..zWidth,
    f ![u,v,s,z]

def genericIntegral (f : Four→ℝ) := cellIntegral 1 (1/4) f
def smallIntegral (f : Four→ℝ) := cellIntegral (1/2) (1/4) f

theorem cell_const (a b c : ℝ) : cellIntegral a b (fun _=>c)=a*b*c := by
  simp [cellIntegral,smul_eq_mul]; ring

theorem integrals (c p : ℝ) (other : Components) (Y : TransverseField) (x y : ℝ) :
    genericIntegral (density c p other Y x y)=(c+p)/4 ∧
    smallIntegral (density c p other Y (1/4) (1/4))=(c+p)/8 := by
  have const (i j : ℝ) : density c p other Y i j=fun _=>c+p := by
    funext r; exact pulled_density .. 
  rw [const x y,const (1/4) (1/4),genericIntegral,smallIntegral,cell_const,cell_const]
  constructor <;> ring

/-- Source balance on the covering interval with the 16 unit sources. -/
theorem five_plane_charge {q c : ℝ} (qpos : 0<q) (balance : 0= -16*q-q*4*c/2) : c= -8 := by
  apply (mul_left_cancel₀ qpos.ne' : q*c=q*(-8) → _)
  linarith only [balance]

/-- An exact characterization of the two period tests. -/
theorem tests (p : ℝ) (other : Components) (Y : TransverseField) :
    (PhysicalWall.samePeriod (genericIntegral (density (-8) p other Y 0 0)) (-1/3) ∧
     PhysicalWall.samePeriod (smallIntegral (density (-8) p other Y (1/4) (1/4))) (-1/6)) ↔
     ∃j : ℤ,p=20/3+8*j := by
  rw [(integrals (-8) p other Y 0 0).1,(integrals (-8) p other Y 0 0).2]
  exact PhysicalWall.fixed_flux_branch p

theorem eight_step (c p : ℝ) (other : Components) (Y : TransverseField) :
    genericIntegral (density c (p+8) other Y 0 0)-genericIntegral (density c p other Y 0 0)=2 ∧
    smallIntegral (density c (p+8) other Y (1/4) (1/4))-smallIntegral (density c p other Y (1/4) (1/4))=1 := by
  have i:=integrals c p other Y 0 0
  have j:=integrals c (p+8) other Y 0 0
  rw [i.1,i.2,j.1,j.2]
  constructor <;> ring

end OM5.BundleFlux
