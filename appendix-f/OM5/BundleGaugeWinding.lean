module
public import OM5.BundleGaugeCover
public import OM5.BundleGaugeMonodromy

/-! Actual cubic-stabilizer gauge changes realizing every integer winding
on the wall's generic torus. The explicit ratio of the two transports
is smooth across all identified faces of the cube. -/
@[expose] public noncomputable section
namespace OM5.BundleGaugeChange
open Matrix BundleFrame BundleGaugeCS BundleFrame.Cubic BundleFrame.Exceptional
open BundleProjector (Cube e)
set_option backward.isDefEq.respectTransparency false

private theorem inverse_right {N : Type*} [Fintype N] [DecidableEq N]
    (f : Transport N) (a b : Cube) {K : Mat N} (eq : f.val b=f.val a*K) :
    K*f.inv b=f.inv a := by
  calc _=f.inv a*f.val a*(K*f.inv b) := by rw [f.invMul,one_mul]
       _=f.inv a*(f.val b*f.inv b) := by rw [eq];simp only [mul_assoc]
       _=_ := by rw [f.mulInv,mul_one]

theorem sigma_log (i : Fin 3) (p : Cube) : R V i (p+e 2)=R V i p := by
  have d : D i V.val (p+e 2)=D i V.val p*sigmaMatrix := by
    have h : (fun x=>V.val (x+e 2))=fun x=>V.val x*sigmaMatrix := funext sigma_monodromy
    have shift : D i (fun x=>V.val (x+e 2)) p=D i V.val (p+e 2) := by
      ext a b;exact congrArg (fun m : Cube →L[ℝ] ℂ=>m (e i))
        (fderiv_comp_add_right (f:=fun x=>V.val x a b) (e 2))
    rw [←shift,h,product V.C1 (B:=fun _=>sigmaMatrix) (fun _ _=>contDiff_const)]
    have z : D i (fun _=>sigmaMatrix) p=0 := by ext;simp [D,diff]
    rw [z,mul_zero,add_zero]
  unfold R;rw [d,mul_assoc,inverse_right V p _ (sigma_monodromy p)]

theorem winding_cover (k : ℤ) : cs (cover k V)= -(k:ℂ)/3 := by
  have per (u v : ℝ) : Function.Periodic (fun s=>cubic V ![u,v,s]) 1 := by
    intro s
    have vec : (![u,v,s+1]:Cube)=![u,v,s]+e 2 := by funext j;fin_cases j <;> simp [e]
    simp only [vec,cubic,sigma_log]
  rw [cover_integral k V per]
  have w : cs V= -(1/3:ℂ) := by
    change (-1/(48*(Real.pi:ℂ)^2))*integral
      (changed (torusPath genX genY) fullTransport)=_
    simpa only [neg_div] using normalized_periodic27
  rw [w];ring

def backwards : Transport Index where
  val := V.inv
  inv := V.val
  smooth := (inFrame_reg (BundleProjector.wall_inverse_smooth 2) 1).smulMat (diagPath_reg _ _ 2)
  smoothInv := V.C1
  mulInv := V.invMul
  invMul := V.mulInv

def turns (n : ℤ) := 1+3*n
def large (n : ℤ) : Transport Index := compose (cover (turns n) V) backwards

theorem group_valued (n : ℤ) (p : Cube) :
    ∃g : stabilizer, g.val.val=(large n).val p := by
  refine ⟨changedGroup (scale (turns n) p)*(changedGroup p)⁻¹,?_⟩
  have eq : (changedGroup p).val.val=V.val p := changed_group_matrix p
  have inv : ((changedGroup p)⁻¹).val.val=V.inv p := by
    have h : ((changedGroup p)⁻¹).val.val*(changedGroup p).val.val=1 :=
      congrArg (fun g:stabilizer=>g.val.val) (inv_mul_cancel (changedGroup p))
    rw [eq] at h
    calc _=((changedGroup p)⁻¹).val.val*(V.val p*V.inv p) := by rw [V.mulInv,mul_one]
         _=V.inv p := by rw [←mul_assoc,h,one_mul]
  change (changedGroup _).val.val*((changedGroup p)⁻¹).val.val=V.val _*V.inv p
  rw [inv,changed_group_matrix];rfl

private theorem sigma_repeat (n : ℤ) (p : Cube) :
    V.val (p+(turns n:ℝ) • e 2)=V.val p*sigmaMatrix := by
  let F : ℝ→Mat Index := fun s=>V.val (p+s • e 2)
  have step (s : ℝ) : F (s+1)=F s*sigmaMatrix := by
    simpa [F,add_smul,add_assoc] using sigma_monodromy (p+s • e 2)
  have period : Function.Periodic F 3 := by
    intro s;rw [show s+3=s+1+1+1 by ring,step,step,step, mul_assoc,mul_assoc]
    rw [show sigmaMatrix*(sigmaMatrix*sigmaMatrix)=sigmaMatrix^3 by noncomm_ring,sigma_cube,mul_one]
  have z := (period.zsmul n) 1
  have h : (turns n:ℝ)=1+n • (3:ℝ) := by simp [turns,zsmul_eq_mul];ring
  change F (turns n)=_
  rw [h,z,show (1:ℝ)=0+1 by norm_num,step]
  simp [F]

private theorem ratio {a b x y : Cube} {K : Mat Index}
    (h : V.val b=V.val a*K) (q : V.val y=V.val x*K) :
    V.val b*V.inv y=V.val a*V.inv x := by
  rw [h,mul_assoc,inverse_right V x y q]

theorem glued (n : ℤ) : TorusGauge (large n) := by
  intro i p hp
  have split (x : Cube) (j : Fin 3) :
      scale (turns n) (x+e j)=scale (turns n) x+factor (turns n) j • e j := by rw [map_add,scale_basis]
  fin_cases i
  · filter_upwards with x
    change V.val (scale _ (x+e 0))*V.inv (x+e 0)=_
    apply ratio _ (u_monodromy x)
    rw [split,show factor (turns n) 0=1 by rfl,one_smul];exact u_monodromy _
  · change p 1=0 at hp
    have c : ContinuousAt (fun x : Cube=>x 1) p := (continuous_apply 1).continuousAt
    filter_upwards [continuousAt_const.eventually_lt c (by rw [hp];norm_num : -1/4<p 1),
      c.eventually_lt continuousAt_const (by rw [hp];norm_num : p 1<1/4)] with x xl xr
    have sv : scale (turns n) x 1=x 1 := by simp [scale_apply,factor]
    change V.val (scale _ (x+e 1))*V.inv (x+e 1)=_
    apply ratio _ (v_monodromy x xl.le xr.le)
    rw [split,show factor (turns n) 1=1 by rfl,one_smul]
    exact v_monodromy _ (sv ▸ xl.le) (sv ▸ xr.le)
  · filter_upwards with x
    change V.val (scale _ (x+e 2))*V.inv (x+e 2)=_
    apply ratio _ (sigma_monodromy x)
    rw [split];exact sigma_repeat n _

private theorem product_cover (n : ℤ) (p : Cube) :
    cubic (compose (large n) V) p=cubic (cover (turns n) V) p := by
  have val : (compose (large n) V).val=(cover (turns n) V).val := by
    funext x;change V.val _*V.inv x*V.val x=_
    rw [mul_assoc,V.invMul, mul_one];rfl
  have inv : (compose (large n) V).inv=(cover (turns n) V).inv := by
    funext x;change V.inv x*(V.val x*V.inv _)=_
    rw [←mul_assoc,V.invMul,one_mul];rfl
  simp only [cubic,R,val,inv]

/-- In this family every integer winding is realized and the real CS lifts
of the same wall connection differ by exactly that integer. -/
theorem all_windings (n : ℤ) :
    TorusGauge (large n) ∧ cs (large n)= -(n:ℂ) ∧ cs (compose (large n) V)= -(1/3:ℂ)-n := by
  have cv : cs (compose (large n) V)=cs (cover (turns n) V) := by
    unfold cs;rw [funext (product_cover n)]
  have v : cs V= -(1/3:ℂ) := by
    change (-1/(48*(Real.pi:ℂ)^2))*integral
      (changed (torusPath genX genY) fullTransport)=_
    simpa only [neg_div] using normalized_periodic27
  have add : cs (compose (large n) V)=cs (large n)+cs V := by
    unfold cs;rw [integrated (collar_matching (glued n)) (show Matching (R V) from periodic27),mul_add]
  rw [winding_cover] at cv
  rw [v] at add
  unfold turns at cv;push_cast at cv
  exact ⟨glued n,by linear_combination cv-add,by linear_combination cv⟩

end OM5.BundleGaugeChange
