module
public import OM5.BundleProjectorFaces
public import OM5.BundleCollar

/-! A disk filling of the generic torus. The angular connection is
switched on in an annulus and is zero near the polar-coordinate origin.
The radial characteristic-form integral is independent of the switching
function with the prescribed endpoint values. -/
@[expose] public noncomputable section
namespace OM5.BundleFilling
open MeasureTheory Matrix BundleProjector

def taper (r : ℝ) := Real.smoothTransition (2*r-1/2)
theorem inside (r : ℝ) (h : r≤1/4) : taper r=0 := Real.smoothTransition.zero_of_nonpos (by linarith : 2*r-1/2≤0)
theorem outside (r : ℝ) (h : 3/4≤r) : taper r=1 := Real.smoothTransition.one_of_one_le (by linarith : 1≤2*r-1/2)
theorem smooth (n : ℕ) : ContDiff ℝ n taper := Real.smoothTransition.contDiff.comp (by fun_prop)

theorem profile_integral (f : ℝ→ℝ) (c : ContDiff ℝ 1 f) (s : f 0=0) (e : f 1=1) :
    (∫r in (0:ℝ)..1,deriv f r*(6*(f r-(f r)^2)))=1 := by
  have d (r : ℝ) : HasDerivAt (fun x=>3*(f x)^2-2*(f x)^3)
      (deriv f r*(6*(f r-(f r)^2))) r := by
    have h := ((c.differentiable (by norm_num)) r).hasDerivAt
    convert ((h.pow 2).const_mul 3).sub ((h.pow 3).const_mul 2) using 1 <;> ring
  have cc : Continuous (fun r=>deriv f r*(6*(f r-(f r)^2))) :=
    (c.continuous_deriv (by norm_num)).mul (continuous_const.mul (c.continuous.sub (c.continuous.pow 2)))
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun r _=>d r) (cc.intervalIntegrable ..),s,e]; norm_num

def right (u v σ : ℝ) (L : M) := BundleCollar.rightCoeff (wallU u v σ) (wallU u v σ)⁻¹ L

/-- In polar order (r,u,v,σ); normal curvature contributes f', and
tangential curvature contributes f²-f. -/
def pontryagin (f : ℝ→ℝ) (u v σ r : ℝ) := deriv f r * BundleCollar.density (f r)
  (right u v σ (logsU u v σ)) (right u v σ (logsV u v σ)) (right u v σ (logsSigma u v σ))

theorem radial (f : ℝ→ℝ) (c : ContDiff ℝ 1 f) (s : f 0=0) (e : f 1=1) (u v σ : ℝ) :
    (∫r in (0:ℝ)..1,pontryagin f u v σ r)=density u v σ := by
  have inv : (wallU u v σ)⁻¹*wallU u v σ=1 := by
    rw [wallU_inverse]; exact (transport_inverse ..).1
  unfold pontryagin right
  simp_rw [BundleCollar.factor _ _ inv,←mul_assoc]
  rw [intervalIntegral.integral_mul_const]
  simp_rw [mul_assoc (deriv f _) 6]
  rw [profile_integral f c s e,one_mul]
  rfl

def fillingIntegral (f : ℝ→ℝ) := ∫u in (0:ℝ)..1,∫v in (0:ℝ)..1,∫σ in (0:ℝ)..1,∫r in (0:ℝ)..1,pontryagin f u v σ r

theorem any_profile (f : ℝ→ℝ) (c : ContDiff ℝ 1 f) (s : f 0=0) (e : f 1=1) :
    fillingIntegral f= -1/3 := by
  unfold fillingIntegral; simp_rw [radial f c s e]; exact generic_cube

theorem filled_value : fillingIntegral taper= -1/3 :=
  any_profile taper (smooth 1) (inside 0 (by norm_num)) (outside 1 (by norm_num))

/-- A parameter cell of the filling T² × D². The first two coordinates
are in R/Z, the complex coordinate in the target disk has its Euclidean
topology. Use the cell on 0≤r,u,v,σ≤1. -/
abbrev Target := UnitAddCircle × UnitAddCircle × ℂ
def polar (r u v σ : ℝ) : Target :=
  ((u:UnitAddCircle),(v:UnitAddCircle),(r:ℂ)*Complex.exp ((2*Real.pi*σ:ℝ)*Complex.I))
def surface (u v σ : ℝ) := polar 1 u v σ

theorem oriented_cell (r u v σ : ℝ) :
    polar r (u+1) v σ=polar r u v σ ∧ polar r u (v+1) σ=polar r u v σ ∧
    polar r u v (σ+1)=polar r u v σ ∧ polar 0 u v σ=polar 0 u v 0 := by
  have w : Complex.exp ((2*Real.pi*(σ+1):ℝ)*Complex.I)=Complex.exp ((2*Real.pi*σ:ℝ)*Complex.I) := by
    rw [show ((2*Real.pi*(σ+1):ℝ):ℂ)*Complex.I=((2*Real.pi*σ:ℝ):ℂ)*Complex.I+2*(Real.pi:ℂ)*Complex.I by push_cast; ring,
      Complex.exp_add,Complex.exp_two_pi_mul_I,mul_one]
  push_cast at w
  simp [polar,w]

/-- Evaluation of the alternating boundary of the polar four-cell by a
turn-valued cochain. The r=0 face factors through T². -/
def polarBoundary (h : (ℝ→ℝ→ℝ→Target)→UnitAddCircle) :=
  h (polar 1)-h (polar 0)-
  (h (fun r v σ=>polar r 1 v σ)-h (fun r v σ=>polar r 0 v σ))+
  (h (fun r u σ=>polar r u 1 σ)-h (fun r u σ=>polar r u 0 σ))-
  (h (fun r u v=>polar r u v 1)-h (fun r u v=>polar r u v 0))

theorem boundary (h : (ℝ→ℝ→ℝ→Target)→UnitAddCircle)
    (normalized : ∀ g : ℝ→ℝ→Target, h (fun u v _=>g u v)=0) :
    polarBoundary h=h surface := by
  have ueq : (fun r v σ=>polar r 1 v σ)=(fun r v σ=>polar r 0 v σ) := by
    funext r v σ; simpa using (oriented_cell r 0 v σ).1
  have veq : (fun r u σ=>polar r u 1 σ)=(fun r u σ=>polar r u 0 σ) := by
    funext r u σ; simpa using (oriented_cell r u 0 σ).2.1
  have seq : (fun r u v=>polar r u v 1)=(fun r u v=>polar r u v 0) := by
    funext r u v; simpa using (oriented_cell r u v 0).2.2.1
  have zero : polar 0=(fun u v _=>polar 0 u v 0) := by
    funext u v σ; exact (oriented_cell 0 u v σ).2.2.2
  have empty : h (polar 0)=0 := zero ▸ normalized (fun u v=>polar 0 u v 0)
  simp only [polarBoundary,ueq,veq,seq,empty,sub_self,sub_zero,add_zero]
  rfl

/-- Every normalized cochain satisfying the differential-character
boundary law for this cell must give the same boundary phase. This is
a uniqueness statement and does not posit a precomputed boundary phase. -/
theorem forced_value (h : (ℝ→ℝ→ℝ→Target)→UnitAddCircle)
    (normalized : ∀ g : ℝ→ℝ→Target,h (fun u v _=>g u v)=0)
    (stokes : polarBoundary h=(fillingIntegral taper:UnitAddCircle)) :
    h surface=((-1/3:ℝ):UnitAddCircle) := by
  rw [boundary h normalized,filled_value] at stokes
  exact stokes

end OM5.BundleFilling
