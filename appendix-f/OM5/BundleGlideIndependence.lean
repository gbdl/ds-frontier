module
public import OM5.BundleMappingExplicitCertificate
public import OM5.BundleDiscrete
public import Mathlib.Analysis.SpecialFunctions.Complex.Arg

/-! Intrinsic treatment of the smaller cycle. Once the two fibre signs
are fixed, the half-turn is forced into their common diagonal torus.
The Chern evaluation is therefore determined without choosing the
half-turn matrices from any particular equivariant extension. -/
@[expose] public noncomputable section
namespace OM5.BundleGlide
open BundleMapping BundleHolonomy Matrix
open BundleDeterminantLift (circle circle_add circle_int)

def vAxis : Deck := ⟨0,1,0⟩
def halfTurn : Deck := ⟨0,0,1⟩
def uSign : M := diagonal ![-1,1,-1]
def vSign : M := diagonal ![-1,-1,1]

theorem deck_reversals :
    halfTurn*forwardU=forwardU⁻¹*halfTurn ∧ halfTurn*vAxis=vAxis⁻¹*halfTurn := by
  decide +kernel

private theorem axis_power (f : ℤ → Deck) (zero : f 0=1)
    (add : ∀m n, f (m+n)=f m*f n) (k : ℤ) : f 1 ^ k=f k := by
  let a : Multiplicative ℤ →* Deck :=
    { toFun := fun n=> f n.toAdd
      map_one' := zero
      map_mul' := add }
  change a (Multiplicative.ofAdd (1:ℤ)) ^ k = a (Multiplicative.ofAdd k)
  rw [←map_zpow]
  congr 1
  change Multiplicative.ofAdd (k • (1:ℤ))=_
  simp

theorem word_decomposition (g : Deck) :
    g=forwardU ^ g.u * vAxis ^ g.v * halfTurn ^ g.s := by
  have u:=axis_power (fun n=>⟨n,0,0⟩) rfl (by intros;change _=compose _ _;simp [compose,sign]) g.u
  have v:=axis_power (fun n=>⟨0,n,0⟩) rfl (by intros;change _=compose _ _;simp [compose,sign]) g.v
  have s:=axis_power (fun n=>⟨0,0,n⟩) rfl (by intros;change _=compose _ _;simp [compose]) g.s
  change g=((⟨1,0,0⟩:Deck)^g.u)*(⟨0,1,0⟩:Deck)^g.v*(⟨0,0,1⟩:Deck)^g.s
  rw [u,v,s]; change g=compose (compose _ _) _;simp [compose,sign]

private theorem agree {B : Type*} [Monoid B] (r q : Deck→*B) {g : Deck} (h : r g=q g)
    (k : ℤ) : r (g^k)=q (g^k) := by
  have eqinv : r (g⁻¹)=q (g⁻¹) := calc
    r (g⁻¹)=r (g⁻¹)*(q g*q (g⁻¹)) := by rw [←map_mul,mul_inv_cancel,map_one,mul_one]
    _=(r (g⁻¹)*r g)*q (g⁻¹) := by rw [h,mul_assoc]
    _=q (g⁻¹) := by rw [←map_mul,inv_mul_cancel,map_one,one_mul]
  cases k with
  | ofNat n => simp [h]
  | negSucc n => rw [zpow_negSucc,←inv_pow,map_pow,map_pow,eqinv]

theorem representation_ext {B : Type*} [Monoid B] {r q : Deck→*B}
    (u : r forwardU=q forwardU) (v : r vAxis=q vAxis) (s : r halfTurn=q halfTurn) : r=q := by
  ext g
  rw [word_decomposition g]
  simp only [map_mul,agree r q u,agree r q v,agree r q s]

/-- Distinct pairs of signs separate all three magnetic eigenlines. -/
theorem joint_centralizer (m : M) (u : m*uSign=uSign*m) (v : m*vSign=vSign*m) :
    m=diagonal (fun i=>m i i) := by
  ext i j
  have eu := congrFun (congrFun u i) j
  have ev := congrFun (congrFun v i) j
  simp only [uSign,vSign,mul_diagonal,diagonal_mul] at eu ev
  fin_cases i <;> fin_cases j <;> norm_num [diagonal_apply] at * <;> first | linear_combination (eu/2) | linear_combination -(eu/2) | linear_combination (ev/2) | linear_combination -(ev/2)

abbrev U := unitaryGroup (Fin 3) ℂ
def asMatrix (r : Deck→*U) : Deck→*M := (unitaryGroup (Fin 3) ℂ).subtype.comp r

private theorem square_signs : uSign*uSign=1 ∧ vSign*vSign=1 := by
  constructor <;> ext i j <;> fin_cases i <;> fin_cases j <;> norm_num [uSign,vSign,diagonal_mul_diagonal,diagonal_apply,one_apply]

private theorem return_commutes (r : Deck→*U) (x : Deck) (rev : halfTurn*x=x⁻¹*halfTurn)
    (sq : asMatrix r x*asMatrix r x=1) : asMatrix r halfTurn*asMatrix r x=asMatrix r x*asMatrix r halfTurn := by
  have h : r x*r x=1 := Subtype.ext sq
  have i : r (x⁻¹)=r x := by rw [map_inv,inv_eq_of_mul_eq_one_right h]
  have e := congrArg r rev
  simp only [map_mul,i] at e
  exact congrArg Subtype.val e

theorem return_diagonal (r : Deck→*U) (u : asMatrix r forwardU=uSign) (v : asMatrix r vAxis=vSign) :
    asMatrix r halfTurn=diagonal (fun i=>asMatrix r halfTurn i i) := by
  apply joint_centralizer
  · rw [←u];exact return_commutes r _ deck_reversals.1 (u ▸ square_signs.1)
  · rw [←v];exact return_commutes r _ deck_reversals.2 (v ▸ square_signs.2)

def principalTurn (a : ℂ) : ℝ := a.arg/(2*Real.pi)

theorem circle_principal {a : ℂ} (h : ‖a‖=1) : circle (principalTurn a)=a := by
  have e:=Complex.norm_mul_exp_arg_mul_I a
  rw [h,Complex.ofReal_one,one_mul] at e
  unfold circle principalTurn
  rw [show 2*Real.pi*(a.arg/(2*Real.pi))=a.arg by field_simp]
  exact e

def phases (r : Deck→*U) (i : Fin 3) := principalTurn (asMatrix r halfTurn i i)

private theorem diagonal_norm (r : Deck→*U) (h : asMatrix r halfTurn=diagonal (fun i=>asMatrix r halfTurn i i))
    (i : Fin 3) : ‖asMatrix r halfTurn i i‖=1 := by
  have z : asMatrix r halfTurn * star (asMatrix r halfTurn) =1 := (mem_unitaryGroup_iff.mp (r halfTurn).property)
  rw [h,star_eq_conjTranspose,diagonal_conjTranspose,diagonal_mul_diagonal] at z
  have zz := congrFun (congrFun z i) i
  simp only [diagonal_apply_eq,one_apply_eq] at zz
  change (asMatrix r halfTurn i i)*star (asMatrix r halfTurn i i)=1 at zz
  have n := congrArg norm zz
  simp only [norm_mul,norm_star,norm_one] at n
  nlinarith [norm_nonneg (asMatrix r halfTurn i i)]

def split (t : Fin 3→ℝ) : Deck→*M where
  toFun := magneticLines 1 t
  map_one' := by
    ext i j
    change (diagonal fun k=>circle (lift (lines 1 k) (t k) ⟨0,0,0⟩)) i j=_
    simp [lift,coeff,circle,diagonal_apply,one_apply]
  map_mul' := magnetic_lines_law 1 t

theorem split_axes (t : Fin 3→ℝ) :
    split t forwardU=uSign ∧ split t vAxis=vSign ∧ split t halfTurn=diagonal (fun i=>circle (t i)) := by
  have hn : circle (-(1/2:ℝ))= -1 := by rw [BundleMagnetic.circle_neg,BundleMagnetic.half];norm_num
  have hz : circle 0=1 := by simp [circle]
  constructor
  · apply congrArg diagonal;funext i;fin_cases i <;> norm_num [lift,lines,coeff,forwardU,BundleMagnetic.half,hn,hz]
  constructor
  · apply congrArg diagonal;funext i;fin_cases i <;> norm_num [lift,lines,coeff,vAxis,BundleMagnetic.half,hn,hz]
  · apply congrArg diagonal;funext i;simp [lift,coeff,halfTurn]

/-- Classification for all unitary extensions on the threefold cover. -/
theorem magnetic_classification (r : Deck→*U) (u : asMatrix r forwardU=uSign) (v : asMatrix r vAxis=vSign) :
    asMatrix r=split (phases r) := by
  have di:=return_diagonal r u v
  apply representation_ext (u.trans (split_axes _).1.symm) (v.trans (split_axes _).2.1.symm)
  rw [(split_axes _).2.2]
  exact di.trans (congrArg diagonal (funext (fun i=>(circle_principal (diagonal_norm r di i)).symm)))

theorem generic_clock_cube : (mapH du)^3=1 := by
  have d : D^3=1 := Subtype.ext clock_cube
  have t : du^3=1 := funext (fun _=>d)
  change (QuotientGroup.mk' centralSubgroup du)^3=1
  rw [←map_pow,t,map_one]

/-- The clock on the generic torus alone makes the threefold electric
cover factor through the Klein bottle for every small-cycle extension. -/
theorem electric_klein (e : Deck→*H) (frame : H)
    (u : e forwardU=frame*mapH du*frame⁻¹) (g : Deck) :
    e (tripleU g)=e (kleinProjection g) := by
  apply klein_factor
  rw [u,conj_pow,generic_clock_cube,mul_one,mul_inv_cancel]

end OM5.BundleGlide
