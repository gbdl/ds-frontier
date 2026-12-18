module
public import OM5.BundleGaugeClutch

/-! The cubical integral-refinement criterion on the clutching torus.
The universal input is a cochain-level Chern--Weil comparison on its smooth
cubes; no winding, boundary period, or integer for the gauge is an input. -/
@[expose] public noncomputable section
namespace OM5.BundleGaugeClutch
open Matrix BundleFrame BundleGaugeChange BundleGaugeCS
open BundleProjector (Cube e)
set_option backward.isDefEq.respectTransparency false

abbrev Four := Fin 4→ℝ
def Cell (n : ℕ) := {f : (Fin n→ℝ)→Four // ∀k:ℕ, ContDiff ℝ k f}

def face {n : ℕ} (c : Cell (n+1)) (i : Fin (n+1)) (r : ℝ) : Cell n :=
  ⟨fun p=>c.1 (i.insertNth r p), by
    intro k;apply (c.2 k).comp
    apply contDiff_pi.mpr;intro j
    refine i.succAboveCases ?_ (fun l=>?_) j
    · simpa using (contDiff_const : ContDiff ℝ k (fun _:Fin n→ℝ=>r))
    · simpa using (show ContDiff ℝ k (fun p:Fin n→ℝ=>p l) by fun_prop)⟩

def shift {n : ℕ} (v : Fin 4→ℤ) (c : Cell n) : Cell n :=
  ⟨fun p=>c.1 p+fun i=>(v i:ℝ),fun k=>(c.2 k).add contDiff_const⟩

def cob {n : ℕ} {A : Type*} [Ring A] (f : Cell n→A) (c : Cell (n+1)) :=
  ∑i : Fin (n+1), (-1:A)^i.val*(f (face c i 1)-f (face c i 0))

def closedCube : Cell 4 := ⟨id,fun _=>contDiff_id⟩

theorem paired (i : Fin 4) : face closedCube i 1=shift (Pi.single i 1) (face closedCube i 0) := by
  apply Subtype.ext;funext p j
  refine i.succAboveCases ?_ (fun k=>?_) j
  · simp [face,closedCube,shift]
  · simp [face,closedCube,shift,Pi.single_eq_of_ne (i.succAbove_ne k)]

theorem boundary_zero {A : Type*} [Ring A] (h : Cell 3→A)
    (descends : ∀v c,h (shift v c)=h c) : cob h closedCube=0 := by
  simp [cob,paired,descends]

def jacobian (f : Four→Four) (p : Four) := (Matrix.of fun i j=>
  fderiv ℝ (fun x=>f x i) p (Pi.single j 1)).det

theorem jacobian_id (p : Four) : jacobian id p=1 := by
  have d : (Matrix.of (fun i j : Fin 4=>fderiv ℝ (fun x:Four=>x i) p (Pi.single j 1)))=1 := by
    ext i j
    change fderiv ℝ (ContinuousLinearMap.proj (R:=ℝ) (φ:=fun _:Fin 4=>ℝ) i) p (Pi.single j 1)=_
    rw [ContinuousLinearMap.fderiv];simp [Matrix.one_apply,Pi.single_apply,eq_comm]
  rw [jacobian,show (fun (i j : Fin 4)=>fderiv ℝ (fun x:Four=>id x i) p (Pi.single j 1))=
    (fun i j=>fderiv ℝ (fun x:Four=>x i) p (Pi.single j 1)) from rfl,d,det_one]

variable {N : Type*} [Fintype N] [DecidableEq N]

def integrateFour (f : Four→ℂ) : ℂ :=
  integral (fun p=>∫r in (0:ℝ)..1, f (Fin.cons r p))

/-- The pullback on lifted smooth 4-cubes. The first torus coordinate
is the clutching circle; the fourth integral is taken first for convenience. -/
def chernIntegral (g : Transport N) (c : Cell 4) : ℂ :=
  integrateFour fun x =>
    let y := c.1 x
    (jacobian c.1 x:ℂ)*density g (Fin.tail y) (Int.fract (y 0))

theorem fundamental_integral (g : Transport N) : chernIntegral g closedCube=cs g := by
  unfold chernIntegral integrateFour
  simp only [closedCube,id_eq,jacobian_id,Complex.ofReal_one,one_mul,Fin.tail_cons,Fin.cons_zero]
  rw [←integral_curvature]
  congr 1;funext p
  apply intervalIntegral.integral_congr
  intro r hr
  rw [Set.uIcc_of_le (by norm_num : (0:ℝ)≤1)] at hr
  rcases hr.2.eq_or_lt with e|l
  · subst r
    simp [curvature,radialWeight,BundleFilling.inside 0 (by norm_num),BundleFilling.outside 1 (by norm_num)]
  · change density g p (Int.fract r)=density g p r
    rw [Int.fract_eq_self.mpr ⟨hr.1,l⟩]

/-- The gauge identification glues both connection germs on the radial seam. -/
theorem seam (g : Transport N) (i : Fin 3) (x : Cube) (r : ℝ)
    (lo : -1/4≤r) (hi : r≤1/4) :
    B g (r+1) i x=g.val x*B g r i x*g.inv x-R g i x := by
  simp [B,BundleFilling.inside r hi,BundleFilling.outside (r+1) (by linarith)]

private theorem cubic_period {g : Transport N} (h : Periodic g) (i : Fin 3) :
    Function.Periodic (cubic g) (e i) := by
  have val : (fun p=>g.val (p+e i))=g.val := funext (h i)
  have d (j : Fin 3) (p : Cube) : D j g.val (p+e i)=D j g.val p := by
    have shift : D j (fun x=>g.val (x+e i)) p=D j g.val (p+e i) := by
      ext a b;exact congrArg (fun m:Cube →L[ℝ] ℂ=>m (e j))
        (fderiv_comp_add_right (f:=fun x=>g.val x a b) (e i))
    rw [←shift,val]
  intro p
  have inv : g.inv (p+e i)=g.inv p := by
    calc _=g.inv (p+e i)*(g.val p*g.inv p) := by rw [g.mulInv,mul_one]
         _=g.inv p := by rw [←mul_assoc,←h i p,g.invMul,one_mul]
  simp only [cubic,R,d,inv]

private theorem cubic_lattice_period {g : Transport N} (h : Periodic g) (v : Fin 4→ℤ) :
    Function.Periodic (cubic g) (fun j:Fin 3=>(v j.succ:ℝ)) := by
  have coords : (fun j:Fin 3=>(v j.succ:ℝ))=
      v 1 • e 0+v 2 • e 1+v 3 • e 2 := by
    funext j;fin_cases j <;> simp [e]
  rw [coords]
  exact (((cubic_period h 0).zsmul _).add_period ((cubic_period h 1).zsmul _)).add_period ((cubic_period h 2).zsmul _)

private theorem jacobian_shift (v : Fin 4→ℤ) (c : Cell 4) (x : Four) :
    jacobian (shift v c).val x=jacobian c.val x := by
  unfold jacobian;congr 2;funext i j
  change fderiv ℝ (fun y=>c.val y i+(v i:ℝ)) x (Pi.single j 1)=_
  rw [fderiv_add_const]

private theorem density_shift {g : Transport N} (h : Periodic g) (v : Fin 4→ℤ) (y : Four) :
    density g (Fin.tail y+fun j=>(v j.succ:ℝ)) (Int.fract (y 0+(v 0:ℝ)))=
      density g (Fin.tail y) (Int.fract (y 0)) := by
  simp only [Int.fract_add_intCast, curvature, cubic_lattice_period h v (Fin.tail y)]

/-- The curvature integral is a cochain on cubes modulo the period lattice. -/
theorem chern_descends {g : Transport N} (h : Periodic g) (v : Fin 4→ℤ) (c : Cell 4) :
    chernIntegral g (shift v c)=chernIntegral g c := by
  unfold chernIntegral
  apply congrArg integrateFour
  funext x
  exact congrArg₂ (fun a b : ℂ=>a*b)
    (congrArg Complex.ofReal (jacobian_shift v c x)) (density_shift h v (c.val x))

/-- An integral 4-class and a degree-three cochain realizing its
Chern--Weil comparison on all lifted smooth cubes of the clutching torus.
The scale allows other traces of the same level. -/
structure IntegralComparison (k : ℝ) (g : Transport N) where
  characteristic : Cell 4→ℤ
  correction : Cell 3→ℂ
  integral_descends : ∀v c,characteristic (shift v c)=characteristic c
  real_descends : ∀v c,correction (shift v c)=correction c
  closed : ∀c : Cell 5,cob characteristic c=0
  chern_weil : ∀c,(k:ℂ)*chernIntegral g c=(characteristic c:ℂ)+cob correction c

theorem winding_characteristic {k : ℝ} {g : Transport N} (C : IntegralComparison k g) :
    (k:ℂ)*cs g=(C.characteristic closedCube:ℂ) := by
  have eq := C.chern_weil closedCube
  rwa [fundamental_integral,boundary_zero _ C.real_descends,add_zero] at eq

/-- A frame-independent wall phase for any gauge with the level-one
clutching comparison, in any homotopy component. -/
theorem wall_characteristic (g : Transport BundleFrame.Cubic.Index) (periodic : Periodic g)
    (C : IntegralComparison 1 g) :
    cs (compose g V)= -(1/3:ℂ)+(C.characteristic closedCube:ℂ) ∧
    ((cs (compose g V)).re:UnitAddCircle)=((-(1/3:ℝ)):UnitAddCircle) := by
  have cr : cs g=(C.characteristic closedCube:ℂ) := by simpa using winding_characteristic C
  have e : cs (compose g V)= -(1/3:ℂ)+(C.characteristic closedCube:ℂ) := by
    rw [wall_gauge_change _ periodic,cr];ring
  refine ⟨e,?_⟩
  rw [e];simp [AddCircle.coe_add]

end OM5.BundleGaugeClutch
