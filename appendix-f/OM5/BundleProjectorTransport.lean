module
public import OM5.BundleProjector

/-! Actual transport and logarithmic derivatives in the clock--shift gauge. -/
@[expose] public noncomputable section
namespace OM5.BundleProjector
open Matrix PhysicalWall
open scoped Matrix
set_option backward.isDefEq.respectTransparency false

def conjBy (F Fi X : M) := F*X*Fi

theorem conjBy_mul {F Fi : M} (inv : Fi*F=1) (A B : M) :
    conjBy F Fi A * conjBy F Fi B=conjBy F Fi (A*B) := by
  calc _ = F*A*(Fi*F)*B*Fi := by simp only [conjBy,mul_assoc]
       _ = _ := by simp only [inv,mul_one,conjBy,mul_assoc]

theorem conjBy_sub (F Fi A B : M) : conjBy F Fi A-conjBy F Fi B=conjBy F Fi (A-B) := by
  simp [conjBy,mul_sub,sub_mul]

theorem conjBy_trace {F Fi : M} (inv : Fi*F=1) (A : M) : (conjBy F Fi A).trace=A.trace := by
  rw [conjBy,trace_mul_comm (F*A),←mul_assoc,inv,one_mul]

private theorem inverse_jet {F Fi : ℝ→M} {C : M} {x : ℝ}
    (j : Jet F (F x*C) x) (smooth : ∀i k,DifferentiableAt ℝ (fun t=>Fi t i k) x)
    (inv : ∀t,F t*Fi t=1) (rev : Fi x*F x=1) : Jet Fi (-C*Fi x) x := by
  have b : Jet Fi (dm Fi x) x := fun i k=>(smooth i k).hasDerivAt
  have e := (j.mul b).value
  simp_rw [inv] at e
  have z := (jet_const 1 x).value
  rw [z] at e
  have d := congrArg (fun a : M=>Fi x*a) e
  change Fi x*0=Fi x*(F x*C*Fi x+F x*dm Fi x) at d
  rw [mul_zero,mul_add,←mul_assoc,←mul_assoc,←mul_assoc,rev,one_mul,one_mul] at d
  have eq : dm Fi x = -C*Fi x := by rw [neg_mul]; exact eq_neg_of_add_eq_zero_right d.symm
  rwa [←eq]

private theorem changing_frame {F Fi : ℝ→M} {C : M} {x : ℝ} (A : M)
    (j : Jet F (F x*C) x) (b : Jet Fi (-C*Fi x) x) :
    Jet (fun t=>conjBy (F t) (Fi t) A) (conjBy (F x) (Fi x) (C*A-A*C)) x := by
  have h := (j.mul (jet_const A x)).mul b
  change Jet (fun t=>F t*A*Fi t) (F x*(C*A-A*C)*Fi x) x
  convert h using 1 <;> noncomm_ring

private theorem changing_matrix (F Fi : M) {A : ℝ→M} {D : M} {x : ℝ} (j : Jet A D x) :
    Jet (fun t=>conjBy F Fi (A t)) (conjBy F Fi D) x := by
  simpa only [conjBy,mul_zero,zero_mul,add_zero,zero_add] using ((jet_const F x).mul j).mul (jet_const Fi x)

def spectrum (b : ℂ) (σ : ℝ) : M := diagonal ![phase (-2*b) σ,phase b σ,phase b σ]
def Tσ : M := diagonal ![-2*iu,iu,iu]
def U (u v σ : ℝ) := conjBy (frame u v) (inverseFrame u v) (spectrum iu σ)
def Ui (u v σ : ℝ) := conjBy (frame u v) (inverseFrame u v) (spectrum (-iu) σ)

theorem spectrum_inv (b : ℂ) (σ : ℝ) : spectrum (-b) σ*spectrum b σ=1 := by
  simp only [spectrum,diagonal_mul_diagonal,←diagonal_one]
  congr 1;funext i;fin_cases i <;> simp [phase,←Complex.exp_add,←add_mul]

theorem transport_inverse (u v σ : ℝ) : Ui u v σ*U u v σ=1 ∧ U u v σ*Ui u v σ=1 := by
  have h := frame_inverse u v
  have a := spectrum_inv iu σ
  have b : spectrum iu σ*spectrum (-iu) σ=1 := by simpa using spectrum_inv (-iu) σ
  constructor <;> unfold Ui U <;> rw [conjBy_mul h.2] <;> simp [a,b,conjBy,h.1]

private theorem frame_inv_u (u v : ℝ) : Jet (fun t=>inverseFrame t v) (-tangentU v*inverseFrame u v) u := by
  apply inverse_jet (frame_u u v) _ (fun t=>(frame_inverse t v).1) (frame_inverse u v).2
  have j := (jet_const (Ri v) u).mul (jetY (-iu) u)
  exact fun i k=>(j i k).differentiableAt

private theorem frame_inv_v (u v : ℝ) : Jet (inverseFrame u) (-tangentV*inverseFrame u v) v := by
  apply inverse_jet (frame_v u v) _ (fun t=>(frame_inverse u t).1) (frame_inverse u v).2
  have d (i k : Fin 3) : DifferentiableAt ℝ (fun t=>Ri t i k) v := by
    fin_cases i <;> fin_cases k <;> simp [Ri,rot] <;> fun_prop
  have j : Jet Ri (dm Ri v) v := fun i k=>(d i k).hasDerivAt
  exact fun i k=>((j.mul (jet_const (Y (-iu) u) v)) i k).differentiableAt

private theorem jetSpec (σ : ℝ) : Jet (spectrum iu) (spectrum iu σ*Tσ) σ := by
  intro i j; fin_cases i <;> fin_cases j <;> simp [spectrum,Tσ,diagonal_mul_diagonal,diagonal_apply] <;>
    first | simpa [neg_mul] using! phase_jet (-2*iu) σ | exact phase_jet _ _ | exact hasDerivAt_const _ _

theorem dU_u (u v σ : ℝ) : dm (fun t=>U t v σ) u=
    conjBy (frame u v) (inverseFrame u v) (tangentU v*spectrum iu σ-spectrum iu σ*tangentU v) :=
  (changing_frame _ (frame_u u v) (frame_inv_u u v)).value

theorem jet_Uv (u v σ : ℝ) : Jet (fun t=>U u t σ)
    (conjBy (frame u v) (inverseFrame u v) (tangentV*spectrum iu σ-spectrum iu σ*tangentV)) v :=
  changing_frame _ (frame_v u v) (frame_inv_v u v)

theorem dU_v (u v σ : ℝ) : dm (fun t=>U u t σ) v=
    conjBy (frame u v) (inverseFrame u v) (tangentV*spectrum iu σ-spectrum iu σ*tangentV) :=
  (changing_frame _ (frame_v u v) (frame_inv_v u v)).value

theorem dU_σ (u v σ : ℝ) : dm (U u v) σ=conjBy (frame u v) (inverseFrame u v) (spectrum iu σ*Tσ) :=
  (changing_matrix (frame u v) (inverseFrame u v) (jetSpec σ)).value

def Lu (σ v : ℝ) : M :=
  let w := rotor σ
  let sc : ℂ := (Real.sin v)*(Real.cos v)
  projectorOffDiagonal ((w-1)/w*(-iu*sc)) ((w-1)*(iu*sc))
def Lv (σ : ℝ) : M := projectorOffDiagonal ((rotor σ-1)/rotor σ) (rotor σ-1)

private theorem phase_pair (a b : ℂ) (σ : ℝ) : phase a σ*phase b σ=phase (a+b) σ := by simp [phase,add_mul,Complex.exp_add]

private theorem phase_rotor (σ : ℝ) : phase (-3*iu) σ=rotor σ := by
  unfold phase iu κ rotor; congr 1; push_cast; ring

private theorem diag_comm (σ : ℝ) (C : M) :
    spectrum (-iu) σ*(C*spectrum iu σ-spectrum iu σ*C)=spectrum (-iu) σ*C*spectrum iu σ-C := by
  rw [mul_sub,←mul_assoc,←mul_assoc,spectrum_inv,one_mul]

private theorem diag_comm_slots (v σ : ℝ) :
    spectrum (-iu) σ*(tangentU v*spectrum iu σ-spectrum iu σ*tangentU v)=Lu σ v ∧
    spectrum (-iu) σ*(tangentV*spectrum iu σ-spectrum iu σ*tangentV)=Lv σ := by
  have factor (i j : Fin 3) (C : M) :
      (spectrum (-iu) σ*C*spectrum iu σ-C) i j =
      ((![phase (-2*(-iu)) σ,phase (-iu) σ,phase (-iu) σ] : Fin 3→ℂ) i*
      (![phase (-2*iu) σ,phase iu σ,phase iu σ] : Fin 3→ℂ) j-1)*C i j := by
    simp [spectrum,sub_mul];ring
  have w (a : ℂ) : phase a σ*phase (-a) σ=1 := phase_cancel a σ
  have dd (a : ℂ) : phase (-a) σ*phase a σ=1 := by rw [mul_comm,w]
  have z : rotor σ≠0 := Complex.exp_ne_zero _
  have qp : phase (-iu) σ*phase (-2*iu) σ=rotor σ := by rw [phase_pair,←phase_rotor];congr 1;ring
  have pq : phase (-2*(-iu)) σ*phase iu σ=(rotor σ)⁻¹ := by
    rw [phase_pair,←phase_rotor,phase,phase,←Complex.exp_neg]
    congr 1;ring
  constructor <;> rw [diag_comm] <;> ext i j <;> rw [factor] <;>
    fin_cases i <;> fin_cases j <;>
    dsimp [Lu,Lv,projectorOffDiagonal,tangentU,tangentV] <;>
    simp only [pq,qp,dd,
      show phase (-2*(-iu)) σ*phase (-2*iu) σ=1 by rw [show -2*(-iu)=-(-2*iu) by ring,dd],mul_zero,mul_one,sub_self,zero_mul] <;>
    (try field_simp [z]) <;> ring <;> simp

theorem logarithms (u v σ : ℝ) :
    Ui u v σ*dm (fun t=>U t v σ) u=conjBy (frame u v) (inverseFrame u v) (Lu σ v) ∧
    Ui u v σ*dm (fun t=>U u t σ) v=conjBy (frame u v) (inverseFrame u v) (Lv σ) ∧
    Ui u v σ*dm (U u v) σ=conjBy (frame u v) (inverseFrame u v) Tσ := by
  have h := frame_inverse u v
  simp only [Ui,dU_u,dU_v,dU_σ,conjBy_mul h.2,(diag_comm_slots v σ).1,(diag_comm_slots v σ).2,
    ←mul_assoc,spectrum_inv,one_mul,true_and]

end OM5.BundleProjector
