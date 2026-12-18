module
public import OM5.BundleProjectorFlat

/-! Face transformations of the actual matrix coefficients of the connection.
The v identity holds on an open neighborhood of the gluing face. -/
@[expose] public noncomputable section
namespace OM5.BundleProjector
open Matrix PhysicalWall Filter
open scoped Topology Matrix
set_option backward.isDefEq.respectTransparency false

private theorem deriv_const (K : M) (i : Fin 3) (p : Cube) :
    coordDeriv i (fun _=>K) p=0 := by ext a b;simp [coordDeriv]

private theorem coeff_intertwine (p w : Cube) (i : Fin 3) (K L : M)
    (h : ∀ᶠ x in 𝓝 p,q (x+w)*K=L*q x) :
    coeff i (p+w)*L=L*coeff i p := by
  have point : q (p+w)*K=L*q p := h.self_of_nhds
  have left : qi (p+w)*q (p+w)=1 := (transport_inverse ..).1
  have right : q p*qi p=1 := (transport_inverse ..).2
  have inv : qi (p+w)*L=K*qi p := by
    calc qi (p+w)*L=qi (p+w)*(L*q p)*qi p := by simp only [mul_assoc,right,mul_one]
         _=K*qi p := by rw [←point,←mul_assoc,left,one_mul]
  have diff (x : Cube) (a b : Fin 3) := ((wall_transport_smooth 1) a b).differentiable (by norm_num) x
  have dpoint :
      coordDeriv i (fun x=>q (x+w)*K) p=coordDeriv i (fun x=>L*q x) p := by
    ext a b
    have hh : (fun x=> (q (x+w)*K) a b) =ᶠ[𝓝 p] (fun x=>(L*q x) a b) :=
      h.mono (fun x e=>congrArg (fun m : M=>m a b) e)
    exact congrArg (fun A : Cube →L[ℝ] ℂ=>A (e i)) hh.fderiv_eq
  have shift : coordDeriv i (fun x=>q (x+w)) p=coordDeriv i q (p+w) := by
    ext a b; exact congrArg (fun A : Cube →L[ℝ] ℂ=>A (e i))
      (fderiv_comp_add_right (f:=fun x=>q x a b) w)
  rw [coordDeriv_mul (A:=fun x=>q (x+w)) (B:=fun _=>K) p i
      (fun a b=>(differentiableAt_comp_add_right w).2 (diff _ a b)) (fun _ _=>differentiableAt_const _),
    coordDeriv_mul (A:=fun _=>L) (B:=q) p i (fun _ _=>differentiableAt_const _) (diff p),
    shift,deriv_const,deriv_const,mul_zero,zero_mul,add_zero,zero_add] at dpoint
  unfold coeff
  rw [neg_mul,mul_neg,mul_assoc,inv,←mul_assoc,dpoint,mul_assoc]

theorem coeff_clock (p : Cube) (i : Fin 3) :
    coeff i (p+e 0)*clock=clock*coeff i p := by
  apply coeff_intertwine
  filter_upwards with x
  simpa [q,e,Pi.single_apply] using u_face (x 0) (x 1) (x 2)

theorem coeff_cycle (p : Cube) (i : Fin 3) (lo : -1/4<p 1) (hi : p 1<1/4) :
    coeff i (p+e 1)*cycle=cycle*coeff i p := by
  apply coeff_intertwine
  have c : ContinuousAt (fun x : Cube=>x 1) p := (continuous_apply 1).continuousAt
  filter_upwards [continuousAt_const.eventually_lt c lo,c.eventually_lt continuousAt_const hi] with x l r
  simpa [q,e,Pi.single_apply] using v_face_collar (x 0) (x 1) (x 2) l.le r.le

theorem coeff_sigma (p : Cube) (i : Fin 3) : coeff i (p+e 2)=coeff i p := by
  have h := coeff_intertwine p (e 2) i 1 (zeta • (1:M)) (by
    filter_upwards with x
    simpa [q,e,Pi.single_apply,Matrix.smul_mul] using sigma_face (x 0) (x 1) (x 2))
  simp only [Matrix.mul_smul,Matrix.smul_mul,mul_one,one_mul] at h
  exact (smul_right_injective M (by simp [zeta] : zeta≠0)) h

end OM5.BundleProjector
