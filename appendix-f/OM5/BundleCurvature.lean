module
public import OM5.BundleFilling
public import OM5.BundleProjectorGluing

/-! Differentiate the interpolating connection itself in radial gauge.
Its Chern--Weil integral agrees with the boundary cube calculation. -/
@[expose] public noncomputable section
namespace OM5.BundleFilling
open BundleProjector Matrix MeasureTheory

theorem coefficient_smooth (n : ℕ) (i : Fin 3) : smoothEntries n (coeff i) := by
  have jet (a b : Fin 3) : ContDiff ℝ n (fun p=>coordDeriv i q p a b) := by
    have h := ((wall_transport_smooth (n+1)) a b).fderiv_right (m:=n) (by norm_cast)
    exact h.clm_apply contDiff_const
  have inv (a b : Fin 3) : ContDiff ℝ n (fun p=>qi p a b) := by
    change ContDiff ℝ n (fun p=>Ui _ _ _ a b)
    have id (p : Cube) : qi p=(q p)ᴴ := (transport_star ..).symm
    simp_rw [show (fun p=>Ui (p 0) (turn (p 1)) (p 2) a b)=(fun p=>qi p a b) from rfl,id]
    exact Complex.conjCLE.contDiff.comp ((wall_transport_smooth n) b a)
  intro a b
  exact (ContDiff.sum (s:=Finset.univ) (fun j _=>(jet a j).mul (inv j b))).neg

def connection (f : ℝ→ℝ) (r : ℝ) (i : Fin 3) (p : Cube) : M := (f r:ℂ) • coeff i p

def tangentialCurvature (f : ℝ→ℝ) (r : ℝ) (i j : Fin 3) (p : Cube) :=
  coordDeriv i (connection f r j) p-coordDeriv j (connection f r i) p+
    BundleCollar.bracket (connection f r i p) (connection f r j p)

def normalCurvature (f : ℝ→ℝ) (r : ℝ) (i : Fin 3) (p : Cube) :=
  dm (fun s=>connection f s i p) r

theorem tangent (f : ℝ→ℝ) (r : ℝ) (i j : Fin 3) (p : Cube) :
    tangentialCurvature f r i j p=((f r:ℂ)^2-(f r:ℂ)) • BundleCollar.bracket (coeff i p) (coeff j p) := by
  have derivs (i j : Fin 3) : coordDeriv i (connection f r j) p=(f r:ℂ) • coordDeriv i (coeff j) p := by
    ext a b
    change fderiv ℝ (fun x=>(f r:ℂ)*(coeff j x a b)) p (e i)=_
    rw [fderiv_const_mul (((coefficient_smooth 1 j) a b).differentiable (by norm_num) p)]
    rfl
  have flat := exterior_flat p i j
  rw [tangentialCurvature,derivs,derivs,←smul_sub]
  change (f r:ℂ) • _+((f r:ℂ) • coeff i p*((f r:ℂ) • coeff j p)-(f r:ℂ) • coeff j p*((f r:ℂ) • coeff i p))=_
  simp only [Matrix.smul_mul,Matrix.mul_smul,smul_smul,←smul_sub]
  rw [←pow_two]
  exact BundleCollar.flat_scale _ _ _ _ flat

theorem normal (f : ℝ→ℝ) (c : ContDiff ℝ 1 f) (r : ℝ) (i : Fin 3) (p : Cube) :
    normalCurvature f r i p=((deriv f r:ℝ):ℂ) • coeff i p := by
  ext a b
  exact (((c.differentiable (by norm_num) r).hasDerivAt.ofReal_comp).mul_const (coeff i p a b)).deriv

def characteristic (f : ℝ→ℝ) (p : Cube) (r : ℝ) : ℝ :=
  ((-(1:ℂ)/(8*(Real.pi:ℂ)^2))*BundleCollar.fourTrace
    (normalCurvature f r 0 p) (normalCurvature f r 1 p) (normalCurvature f r 2 p)
    (tangentialCurvature f r 1 2 p) (tangentialCurvature f r 2 0 p) (tangentialCurvature f r 0 1 p)).re

theorem from_derivatives (f : ℝ→ℝ) (c : ContDiff ℝ 1 f) (u v σ r : ℝ) :
    characteristic f ![u,v,σ] r=pontryagin f u v σ r := by
  have inv : wallU u v σ*(wallU u v σ)⁻¹=1 := by rw [wallU_inverse]; exact (transport_inverse ..).2
  have g (D : M) : right u v σ ((wallU u v σ)⁻¹*D)= -(D*(wallU u v σ)⁻¹) := by
    simp only [right,BundleCollar.rightCoeff,←mul_assoc,inv,one_mul]
  obtain ⟨a,b,d⟩ := coeff_coordinates u v σ
  rw [characteristic,pontryagin]
  simp only [tangent,normal _ c,a,b,d,logsU,logsV,logsSigma,g,BundleCollar.density,BundleCollar.fourTrace,
    Matrix.smul_mul,Matrix.trace_smul,smul_eq_mul]
  rw [←Complex.re_ofReal_mul]
  congr 1
  ring

theorem integrated_curvature (f : ℝ→ℝ) (c : ContDiff ℝ 1 f) (start : f 0=0) (finish : f 1=1) :
    (∫u in (0:ℝ)..1, ∫v in (0:ℝ)..1, ∫σ in (0:ℝ)..1, ∫r in (0:ℝ)..1,
      characteristic f ![u,v,σ] r)= -1/3 := by
  simp_rw [from_derivatives f c]
  exact any_profile f c start finish

end OM5.BundleFilling
