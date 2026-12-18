module
public import OM5.BundleProjectorFaces
public import Mathlib.Analysis.Calculus.Deriv.Pi
public import Mathlib.Analysis.Calculus.Deriv.Star
public import Mathlib.Analysis.Calculus.FDeriv.Symmetric

/-! The exterior derivative of -dU U⁻¹ in the actual smooth coordinates.
All coordDeriv derivatives are Fréchet derivatives applied to basis vectors. -/
@[expose] public noncomputable section
namespace OM5.BundleProjector
open Matrix PhysicalWall
open scoped Matrix
set_option backward.isDefEq.respectTransparency false
abbrev Cube := Fin 3→ℝ
def e (i : Fin 3) : Cube := Pi.single i 1

def coordDeriv (i : Fin 3) (A : Cube→M) (p : Cube) : M :=
  fun a b=>fderiv ℝ (fun x=>A x a b) p (e i)

def smoothEntries (n : ℕ) (A : Cube→M) := ∀ a b, ContDiff ℝ n fun x=>A x a b
def q (p : Cube) := wallU (p 0) (p 1) (p 2)
def qi (p : Cube) := Ui (p 0) (turn (p 1)) (p 2)
def coeff (i : Fin 3) (p : Cube) := -(coordDeriv i q p*qi p)

private theorem smooth_mul {A B : Cube→M} {n : ℕ} (h : smoothEntries n A) (k : smoothEntries n B) :
    smoothEntries n (fun x=>A x*B x) := fun a b=>ContDiff.sum (s:=Finset.univ) (fun j _=>(h a j).mul (k j b))

private theorem smooth_entries (n : ℕ) : smoothEntries n q ∧ smoothEntries n qi := by
  have ofr : ContDiff ℝ n Complex.ofReal := Complex.ofRealCLM.contDiff
  have t : ContDiff ℝ n (fun p : Cube=>turn (p 1)) := (turn_smooth n).comp (by fun_prop)
  have y (b : ℂ) : smoothEntries n (fun p=>Y b (p 0)) := by
    intro a d;fin_cases a <;> fin_cases d <;> simp [Y,diagonal_apply,phase] <;> fun_prop
  have r : smoothEntries n (fun p=>R (turn (p 1))) := by
    intro a d;fin_cases a <;> fin_cases d <;> simp [R,rot,-Complex.ofReal_sin,-Complex.ofReal_cos] <;> fun_prop
  have ri : smoothEntries n (fun p=>Ri (turn (p 1))) := by
    intro a d;fin_cases a <;> fin_cases d <;> simp [Ri,rot,-Complex.ofReal_sin,-Complex.ofReal_cos] <;> fun_prop
  have spec (b : ℂ) : smoothEntries n (fun p=>spectrum b (p 2)) := by
    intro a d;fin_cases a <;> fin_cases d <;> simp [spectrum,diagonal_apply,phase] <;> fun_prop
  exact ⟨smooth_mul (smooth_mul (smooth_mul (y iu) r) (spec iu)) (smooth_mul ri (y (-iu))),
    smooth_mul (smooth_mul (smooth_mul (y iu) r) (spec (-iu))) (smooth_mul ri (y (-iu)))⟩

theorem wall_transport_smooth (n : ℕ) : smoothEntries n q := (smooth_entries n).1

theorem wall_inverse_smooth (n : ℕ) : smoothEntries n qi := (smooth_entries n).2

private theorem slot_jet {A : Cube→M} {p : Cube} (h : ∀a b,DifferentiableAt ℝ (fun x=>A x a b) p) (i : Fin 3) :
    Jet (fun t=>A (Function.update p i t)) (coordDeriv i A p) (p i) := by
  intro a b
  have j : HasFDerivAt (fun x=>A x a b) (fderiv ℝ (fun x=>A x a b) p) (Function.update p i (p i)) := by
    simpa only [Function.update_eq_self] using (h a b).hasFDerivAt
  have coord := hasDerivAt_update p i (p i)
  exact j.comp_hasDerivAt _ coord

theorem partial_coordinates {A : Cube→M} (h : smoothEntries 1 A) (p : Cube) (i : Fin 3) :
    dm (fun t=>A (Function.update p i t)) (p i)=coordDeriv i A p :=
  (slot_jet (fun a b=>(h a b).differentiable (by norm_num) p) i).value

theorem coordDeriv_mul {A B : Cube→M} (p : Cube) (i : Fin 3)
    (h : ∀a b,DifferentiableAt ℝ (fun x=>A x a b) p) (k : ∀a b,DifferentiableAt ℝ (fun x=>B x a b) p) :
    coordDeriv i (fun x=>A x*B x) p=coordDeriv i A p*B p+A p*coordDeriv i B p := by
  have j := ((slot_jet h i).mul (slot_jet k i)).value
  rw [Function.update_eq_self] at j
  have both (a b) : DifferentiableAt ℝ (fun x=>(A x*B x) a b) p :=
    DifferentiableAt.fun_sum (u:=Finset.univ) (fun l _=>(h a l).mul (k l b))
  exact (slot_jet both i).value.symm.trans j

private theorem partial_smooth {A : Cube→M} (h : smoothEntries 2 A) (i : Fin 3) : smoothEntries 1 (coordDeriv i A) := by
  intro a b
  have c : ContDiff ℝ 1 (fderiv ℝ (fun x=>A x a b)) := (h a b).fderiv_right (by norm_num)
  exact c.clm_apply contDiff_const

private theorem partial_commute {A : Cube→M} (h : smoothEntries 2 A) (i j : Fin 3) (p : Cube) :
    coordDeriv i (coordDeriv j A) p=coordDeriv j (coordDeriv i A) p := by
  ext a b
  let f (x : Cube) := A x a b
  have cf : ContDiff ℝ 2 f := h a b
  have cd : DifferentiableAt ℝ (fderiv ℝ f) p := ((cf.fderiv_right (m:=1) (by norm_num)).differentiable (by norm_num)) p
  have ev (k l : Fin 3) :
      coordDeriv k (coordDeriv l A) p a b=fderiv ℝ (fderiv ℝ f) p (e k) (e l) := by
    change fderiv ℝ (fun x=>fderiv ℝ f x (e l)) p _=_
    rw [fderiv_clm_apply cd (differentiableAt_const _)]
    simp
  rw [ev,ev]
  exact cf.contDiffAt.isSymmSndFDerivAt (by norm_num) (e i) (e j)

private theorem partial_qi (i : Fin 3) (p : Cube) : coordDeriv i qi p= -(qi p*coordDeriv i q p*qi p) := by
  have id (x : Cube) : q x*qi x=1 := (transport_inverse ..).2
  have rev : qi p*q p=1 := (transport_inverse ..).1
  have z := coordDeriv_mul (A:=q) (B:=qi) p i (fun a b=>((smooth_entries 1).1 a b).differentiable (by norm_num) p)
    (fun a b=>((smooth_entries 1).2 a b).differentiable (by norm_num) p)
  simp_rw [id] at z
  have zero : coordDeriv i (fun _=>1) p=0 := by ext a b;simp [coordDeriv]
  rw [zero] at z
  have d := congrArg (fun X : M=>qi p*X) z
  change qi p*0=qi p*(coordDeriv i q p*qi p+q p*coordDeriv i qi p) at d
  rw [mul_zero,mul_add,←mul_assoc,←mul_assoc,rev,one_mul] at d
  exact eq_neg_of_add_eq_zero_right d.symm

private theorem dcoeff (i j : Fin 3) (p : Cube) : coordDeriv i (coeff j) p =
    -(coordDeriv i (coordDeriv j q) p*qi p)+(coordDeriv j q p*qi p)*(coordDeriv i q p*qi p) := by
  have k := partial_smooth (smooth_entries 2).1 j
  have h := coordDeriv_mul (A:=coordDeriv j q) (B:=qi) p i (fun a b=>(k a b).differentiable (by norm_num) p)
    (fun a b=>((smooth_entries 1).2 a b).differentiable (by norm_num) p)
  have neg : coordDeriv i (coeff j) p = -coordDeriv i (fun x=>coordDeriv j q x*qi x) p := by
    ext a b
    simp only [coordDeriv,coeff,Matrix.neg_apply,fderiv_fun_neg,_root_.neg_apply]
  rw [neg,h,partial_qi]; noncomm_ring

/-- The ordinary exterior derivative plus commutator of the anti-Hermitian
gauge coefficients vanishes identically, before taking a trace or integrating. -/
theorem exterior_flat (p : Cube) (i j : Fin 3) :
    coordDeriv i (coeff j) p-coordDeriv j (coeff i) p+(coeff i p*coeff j p-coeff j p*coeff i p)=0 := by
  rw [dcoeff,dcoeff,partial_commute (smooth_entries 2).1 i j p]
  unfold coeff; noncomm_ring

/-- The three Fréchet coordinate derivatives agree with the actual derivatives
used in the cubic trace computation. -/
theorem coordinate_derivatives (u v σ : ℝ) :
    coordDeriv 0 q ![u,v,σ]=dm (fun t=>wallU t v σ) u ∧
    coordDeriv 1 q ![u,v,σ]=dm (fun t=>wallU u t σ) v ∧
    coordDeriv 2 q ![u,v,σ]=dm (wallU u v) σ := by
  have h (i : Fin 3) := (partial_coordinates (wall_transport_smooth 1) ![u,v,σ] i).symm
  exact ⟨by simpa [q,Function.update] using h 0,by simpa [q,Function.update] using h 1,
    by simpa [q,Function.update] using h 2⟩

theorem coeff_coordinates (u v σ : ℝ) :
    coeff 0 ![u,v,σ]= -(dm (fun t=>wallU t v σ) u*(wallU u v σ)⁻¹) ∧
    coeff 1 ![u,v,σ]= -(dm (fun t=>wallU u t σ) v*(wallU u v σ)⁻¹) ∧
    coeff 2 ![u,v,σ]= -(dm (wallU u v) σ*(wallU u v σ)⁻¹) := by
  obtain ⟨x,y,z⟩ := coordinate_derivatives u v σ
  simp only [coeff,x,y,z,wallU_inverse]
  exact ⟨rfl,rfl,rfl⟩

/-- The actual coordinate coefficients take values in the Lie algebra of SU(3). -/
theorem coeff_lie (i : Fin 3) (p : Cube) :
    (coeff i p)ᴴ= -(coeff i p) ∧ (coeff i p).trace=0 := by
  have adj (x : Cube) : (q x)ᴴ=qi x := transport_star ..
  have rev : q p*qi p=1 := (transport_inverse ..).2
  have dj : (coordDeriv i q p)ᴴ=coordDeriv i qi p := by
    ext a b
    change star (fderiv ℝ (fun x=>q x b a) p (e i))=fderiv ℝ (fun x=>qi x a b) p (e i)
    simp_rw [←adj,Matrix.conjTranspose_apply,fderiv_star]
    rfl
  constructor
  · have adj' : (qi p)ᴴ=q p := by rw [←adj,conjTranspose_conjTranspose]
    rw [coeff,conjTranspose_neg,conjTranspose_mul,adj',dj,partial_qi,neg_neg,mul_neg,neg_neg,
      ←mul_assoc,←mul_assoc,rev,one_mul]
  · have vec : p=![p 0,p 1,p 2] := by funext m; fin_cases m <;> rfl
    obtain ⟨a,b,c⟩ := coeff_coordinates (p 0) (p 1) (p 2)
    let θ := turn (p 1)
    obtain ⟨x,y,z⟩ := logarithms (p 0) θ (p 2)
    have inv := (frame_inverse (p 0) θ).2
    have off (l r : ℂ) : (projectorOffDiagonal l r).trace=0 := by
      simp [projectorOffDiagonal,Matrix.trace,Fin.sum_univ_succ]
    rw [vec]
    fin_cases i
    · change (coeff 0 ![p 0,p 1,p 2]).trace=0
      rw [a,trace_neg,trace_mul_comm,wallU_inverse]
      unfold wallU
      rw [x,conjBy_trace inv]
      simp [Lu,off]
    · change (coeff 1 ![p 0,p 1,p 2]).trace=0
      rw [b,trace_neg,trace_mul_comm,wallU_inverse,profile_dm,Matrix.mul_smul,y,trace_smul,conjBy_trace inv]
      simp [Lv,off]
    · change (coeff 2 ![p 0,p 1,p 2]).trace=0
      rw [c,trace_neg,trace_mul_comm,wallU_inverse]
      unfold wallU
      rw [z,conjBy_trace inv]
      simp [Tσ,Matrix.trace,Fin.sum_univ_succ];ring

/-- A single smooth transition suffices on an open overlap of the v faces. -/
theorem v_face_collar (u v σ : ℝ) (lo : -1/4≤v) (hi : v≤1/4) :
    wallU u (v+1) σ*cycle=cycle*wallU u v σ := by
  simpa only [wallU,turn_high (v+1) (by linarith),turn_low v hi,turn_high 1 (by norm_num),turn_low 0 (by norm_num)]
    using v_face u σ

end OM5.BundleProjector
