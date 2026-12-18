module

public import OM5.WallPeriod
public import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
public import Mathlib.RingTheory.RootsOfUnity.Complex
public import Mathlib.Topology.Algebra.Module.FiniteDimensionBilinear
public import Mathlib.Tactic

/-! One-sided Hořava–Witten trace, its weak jump and the fixed membrane period.
The torus used for the period has coordinates (u,v,σ) at fixed (x,y), with
t=s=σ. The affine lift also applies slotwise to other tangential components. -/

@[expose] public noncomputable section
namespace OM5.PhysicalWall
open Set MeasureTheory
local notation "𝕋" => AddCircle (1:ℝ)

abbrev WallCycle := Fin 3 → 𝕋

/-- The endpoint exchange on the generic physical wall cycle. -/
def exchange (y : WallCycle) : WallCycle := fun j => y j + ((1/2 : ℝ) : 𝕋)

theorem exchange_twice (y : WallCycle) : exchange (exchange y) = y := by
  funext j
  have half : ((1/2 : ℝ) : 𝕋) + ((1/2 : ℝ) : 𝕋) = 0 := by
    rw [← AddCircle.coe_add]; norm_num [AddCircle.coe_period]
  simp only [exchange, add_assoc, half, add_zero]

/-- A Fourier coefficient or a tensor component can be lifted before performing
any finite projection of its tangential dependence. The normal coordinate is
dimensionless, with endpoints 0 and 1/2. -/
def collar {E : Type*} [AddCommGroup E] [Module ℝ E] (Q : WallCycle → E)
    (z : ℝ) (y : WallCycle) : E :=
  (1-2*z) • Q y - (2*z) • Q (exchange y)

theorem collar_traces {E : Type*} [AddCommGroup E] [Module ℝ E] (Q : WallCycle → E) (y : WallCycle) :
    collar Q 0 y = Q y ∧ collar Q (1/2) y = -Q (exchange y) := by
  norm_num [collar]

theorem collar_exchange {E : Type*} [AddCommGroup E] [Module ℝ E] (Q : WallCycle → E)
    (z : ℝ) (y : WallCycle) : collar Q (1/2-z) (exchange y) = -collar Q z y := by
  unfold collar; rw [exchange_twice]
  have h₁ : (1:ℝ)-2*(1/2-z) = 2*z := by ring
  have h₂ : (2:ℝ)*(1/2-z) = 1-2*z := by ring
  rw [h₁,h₂,neg_sub]

/-- The entire one-sided trace fibre over Q is a translate of the
homogeneous odd-exchange, zero-trace space. -/
theorem trace_fibre {E : Type*} [AddCommGroup E] [Module ℝ E]
    (C : ℝ → WallCycle → E) (Q : WallCycle → E) :
    ((∀ z y, C (1/2-z) (exchange y) = -C z y) ∧ (∀ y, C 0 y = Q y)) ↔
    ∃! H : ℝ → WallCycle → E, (∀ z y, H (1/2-z) (exchange y) = -H z y) ∧
      (∀ y, H 0 y = 0) ∧ C = collar Q + H := by
  constructor
  · rintro ⟨hex,htrace⟩
    refine ⟨C - collar Q, ⟨?_,?_,by abel⟩,?_⟩
    · intro z y; simp only [Pi.sub_apply,hex,collar_exchange]; abel
    · intro y; simp only [Pi.sub_apply,htrace,(collar_traces Q y).1,sub_self]
    · intro H h
      rw [h.2.2]; abel
  · rintro ⟨H,⟨hex,htrace,rfl⟩,_⟩
    exact ⟨fun z y => by simp only [Pi.add_apply,hex,collar_exchange]; abel, fun y => by simp [htrace,(collar_traces Q y).1]⟩

theorem collar_norm {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    (Q : WallCycle → E) {z M : ℝ} (hz : z ∈ Icc 0 (1/2 : ℝ))
    (hM : ∀ y, ‖Q y‖ ≤ M) (y : WallCycle) : ‖collar Q z y‖ ≤ M := by
  have h₁ : 0 ≤ 1-2*z := by linarith [hz.2]
  have h₂ : 0 ≤ 2*z := by linarith [hz.1]
  apply (norm_sub_le _ _).trans
  rw [norm_smul,norm_smul,Real.norm_eq_abs,Real.norm_eq_abs,abs_of_nonneg h₁,abs_of_nonneg h₂]
  nlinarith [mul_le_mul_of_nonneg_left (hM y) h₁,mul_le_mul_of_nonneg_left (hM (exchange y)) h₂]

theorem collar_derivative {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    (Q : WallCycle → E) (z : ℝ) (y : WallCycle) :
    HasDerivAt (fun w => collar Q w y) ((-2:ℝ) • (Q y + Q (exchange y))) z := by
  have lin := (hasDerivAt_id' z).const_mul 2
  have h := (((hasDerivAt_const z (1:ℝ)).sub lin).smul_const (Q y)).sub (lin.smul_const (Q (exchange y)))
  convert h using 1
  · rfl
  simp only [mul_one,smul_add,neg_smul,sub_eq_add_neg,zero_add]

/-- In the oriented jump, the two copies of the interpolant have equal
ordinary derivative a and one-sided traces −q,+q. -/
def weakNormal (q a l : ℝ) (dφ : ℝ → ℝ) :=
  -((∫ z in -l..0, (-q+a*z)*dφ z) + ∫ z in (0:ℝ)..l, (q+a*z)*dφ z)

theorem weak_jump {l : ℝ} (q a : ℝ) {φ dφ : ℝ → ℝ} (hd : ∀ z, HasDerivAt φ (dφ z) z)
    (hc : Continuous dφ) (hl : φ (-l) = 0) (hr : φ l = 0) :
    weakNormal q a l dφ =
      (∫ z in -l..0, a*φ z) + (∫ z in (0:ℝ)..l, a*φ z) + 2*q*φ 0 := by
  have cp := continuous_iff_continuousAt.mpr fun z => (hd z).continuousAt
  have part (b p r : ℝ) :
      (∫ z in p..r, a*φ z) + (∫ z in p..r, (b+a*z)*dφ z) =
        (b+a*r)*φ r - (b+a*p)*φ p := by
    rw [←intervalIntegral.integral_add (f := fun z => a*φ z) (g := fun z => (b+a*z)*dφ z)
      (Continuous.intervalIntegrable (by fun_prop) _ _) (Continuous.intervalIntegrable (by fun_prop) _ _)]
    apply intervalIntegral.integral_eq_sub_of_hasDerivAt
    · intro z _
      convert (((hasDerivAt_id' z).const_mul a).const_add b).mul (hd z) using 1; simp
    · apply Continuous.intervalIntegrable
      exact (continuous_const.mul cp).add ((continuous_const.add (continuous_const.mul continuous_id)).mul hc)
  have h₁ := part (-q) (-l) 0
  have h₂ := part q 0 l
  simp only [hl,hr,mul_zero,add_zero,sub_zero,zero_sub] at h₁ h₂
  unfold weakNormal
  linarith

/-- Any pair of regular one-sided fields has a distributional derivative
given by its ordinary derivatives plus the oriented difference of its
traces. In particular the Bianchi jump is unchanged by any differentiable
homogeneous displacement with vanishing wall trace. -/
theorem weak_one_sided {l : ℝ} {minus plus dminus dplus φ dφ : ℝ → ℝ}
    (hm : ∀ z, HasDerivAt minus (dminus z) z) (hp : ∀ z, HasDerivAt plus (dplus z) z)
    (hd : ∀ z, HasDerivAt φ (dφ z) z) (cm : Continuous dminus) (cp : Continuous dplus)
    (hc : Continuous dφ) (hl : φ (-l) = 0) (hr : φ l = 0) :
    -((∫ z in -l..0, minus z*dφ z)+(∫ z in (0:ℝ)..l, plus z*dφ z)) =
      (∫ z in -l..0, dminus z*φ z)+(∫ z in (0:ℝ)..l, dplus z*φ z)+(plus 0-minus 0)*φ 0 := by
  have cφ := continuous_iff_continuousAt.mpr fun z => (hd z).continuousAt
  have ibp (p r : ℝ) {F dF : ℝ → ℝ} (hF : ∀ z, HasDerivAt F (dF z) z) (cF : Continuous dF) :
      (∫ z in p..r, dF z*φ z)+(∫ z in p..r, F z*dφ z) = F r*φ r-F p*φ p := by
    have c := continuous_iff_continuousAt.mpr fun z => (hF z).continuousAt
    rw [←intervalIntegral.integral_add (f := fun z => dF z*φ z) (g := fun z => F z*dφ z)
      ((cF.mul cφ).intervalIntegrable _ _) ((c.mul hc).intervalIntegrable _ _)]
    exact intervalIntegral.integral_eq_sub_of_hasDerivAt (fun z _ => (hF z).mul (hd z))
      (((cF.mul cφ).add (c.mul hc)).intervalIntegrable _ _)
  have h₁ := ibp (-l) 0 hm cm
  have h₂ := ibp 0 l hp cp
  rw [hl,mul_zero,sub_zero] at h₁
  rw [hr,mul_zero,zero_sub] at h₂
  linarith

/-- The weak derivative of the tangential field with traces −dQ,+dQ,
minus the tangential derivative of its regular normal component. This is
the local wall Bianchi source in G₄/q units. Applying weak_jump to Q itself
gives the contact term which is subtracted in G₄/q = dc − 2δ₁∧Q. -/
theorem weak_bianchi {l : ℝ} (dQ dNormal : ℝ) {φ dφ : ℝ → ℝ}
    (hd : ∀ z, HasDerivAt φ (dφ z) z) (hc : Continuous dφ) (hl : φ (-l) = 0) (hr : φ l = 0) :
    weakNormal dQ dNormal l dφ - (∫ z in -l..0, dNormal*φ z) -
      (∫ z in (0:ℝ)..l, dNormal*φ z) = 2*dQ*φ 0 := by
  rw [weak_jump _ _ hd hc hl hr]; ring

/-- A test against φ(z)=1−4z² on the doubled interval distinguishes the
oriented jump from a source with reversed sign. -/
theorem oriented_test :
    weakNormal 1 0 (1/2) (fun z => -8*z) = 2 ∧
    weakNormal 1 0 (1/2) (fun z => -8*z) ≠ -2 := by
  have hd (z : ℝ) : HasDerivAt (fun z : ℝ => 1-4*z^2) (-8*z) z := by
    convert (hasDerivAt_const z (1:ℝ)).sub (((hasDerivAt_id' z).pow 2).const_mul 4) using 1
    simp; ring
  have h := weak_jump (l := (1/2)) 1 0 hd (by fun_prop) (by norm_num) (by norm_num)
  norm_num at h
  exact ⟨h,by rw [h]; norm_num⟩

section Relative
variable {A W : Type*} [AddCommGroup A] [Module ℝ A] [AddCommGroup W] [Module ℝ W]
/-- The gravitational pairing uses its normalized CS trace. Both changes are
in C₃ units, including the factor q multiplying the gravitational CS period. -/
def relativeShift (T : WallPeriod.Pairings A) (U : WallPeriod.Pairings W)
    (q : ℝ) (a : A) (w : W) :=
  WallPeriod.shift T (q/(16*Real.pi^2)) a - (q/2) * WallPeriod.shift U 1 w

theorem relative_variation (T : WallPeriod.Pairings A) (U : WallPeriod.Pairings W)
    (q : ℝ) (a da : A) (w dw : W) :
    HasDerivAt (fun s : ℝ => relativeShift T U q (a+s • da) (w+s • dw))
      (2*(q/(16*Real.pi^2))*WallPeriod.curvature T a da - q*WallPeriod.curvature U w dw) 0 := by
  convert (WallPeriod.first_variation T (q/(16*Real.pi^2)) a da).sub ((WallPeriod.first_variation U 1 w dw).const_mul (q/2)) using 1
  · rfl
  ring
end Relative

section Trajectories
variable {E W : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [FiniteDimensional ℝ E]
  [NormedAddCommGroup W] [NormedSpace ℝ W] [FiniteDimensional ℝ W]

private theorem path_shift (T : WallPeriod.Pairings E) (g : ℝ)
    {a : ℝ → E} {da : E} {s : ℝ} (hd : HasDerivAt a da s) :
    HasDerivAt (fun t => WallPeriod.shift T g (a t)) (2*g*WallPeriod.curvature T (a s) da) s := by
  classical
  let b := Module.finBasis ℝ E
  let coord (j : Fin (Module.finrank ℝ E)) : E →L[ℝ] ℝ := (b.coord j).toContinuousLinearMap
  have repr (v : E) : ∑ j, (coord j v) • b j = v := b.sum_repr v
  let F (v : E) := g*(2*(∑ i, coord i v*T.flux (b i)) +
    (∑ i, ∑ j, coord i v*(coord j v*T.covariant (b j) (b i))) +
    (2/3)*(∑ i, ∑ j, ∑ k, coord i v*(coord j v*(coord k v*T.triple (b k) (b j) (b i)))))
  have heq : WallPeriod.shift T g = F := by
    funext v
    unfold WallPeriod.shift F
    conv_lhs => rw [←repr v]
    simp only [map_sum,map_smul,LinearMap.sum_apply,LinearMap.smul_apply,smul_eq_mul,Finset.mul_sum]
  have differentiable : Differentiable ℝ (WallPeriod.shift T g) := by
    rw [heq]; unfold F; fun_prop
  have h := (differentiable (a s)).hasFDerivAt
  have curve (t : ℝ) : HasDerivAt (fun u : ℝ => a s + u • da) da t := by
    simpa using ((hasDerivAt_id' t).smul_const da).const_add (a s)
  have h0 : a s = a s + (0:ℝ) • da := by simp
  have line := h.comp_hasDerivAt_of_eq 0 (curve 0) h0
  have hdir := line.unique (WallPeriod.first_variation T g (a s) da)
  exact (h.comp_hasDerivAt s hd).congr_deriv hdir

/-- Nonlinear changes of the metric induce curved trajectories of the wall
connection. On any retained finite-dimensional connection space their joint
CS derivative uses only the instantaneous connection velocities. -/
theorem relative_path (T : WallPeriod.Pairings E) (U : WallPeriod.Pairings W) (q : ℝ)
    {a : ℝ → E} {da : E} {w : ℝ → W} {dw : W} {s : ℝ}
    (ha : HasDerivAt a da s) (hw : HasDerivAt w dw s) :
    HasDerivAt (fun t => relativeShift T U q (a t) (w t))
      (2*(q/(16*Real.pi^2))*WallPeriod.curvature T (a s) da - q*WallPeriod.curvature U (w s) dw) s := by
  convert (path_shift T (q/(16*Real.pi^2)) ha).sub ((path_shift U 1 hw).const_mul (q/2)) using 1
  · rfl
  ring
end Trajectories

/-- Coordinate connection in a fixed chart, with dg i j k = ∂ᵢgⱼₖ. -/
def connection (ginv : Fin 6 → Fin 6 → ℝ) (dg : Fin 6 → Fin 6 → Fin 6 → ℝ)
    (i j k : Fin 6) := (∑ l, ginv k l * (dg i j l + dg j i l - dg l i j)) / 2

/-- The gravitational wall variation needs this derivative of the actual
metric, including variation of the inverse, before applying CS transgression. -/
theorem connection_variation (ginv : ℝ → Fin 6 → Fin 6 → ℝ) (dg : ℝ → Fin 6 → Fin 6 → Fin 6 → ℝ)
    (dinv : Fin 6 → Fin 6 → ℝ) (ddg : Fin 6 → Fin 6 → Fin 6 → ℝ)
    (gi : ∀ k l, HasDerivAt (fun t => ginv t k l) (dinv k l) 0)
    (gd : ∀ k l m, HasDerivAt (fun t => dg t k l m) (ddg k l m) 0) (i j k : Fin 6) :
    HasDerivAt (fun t => connection (ginv t) (dg t) i j k)
    (connection dinv (dg 0) i j k + connection (ginv 0) ddg i j k) 0 := by
  unfold connection
  have h := (HasDerivAt.fun_sum (u := Finset.univ) (fun l _ =>
    (gi k l).mul (((gd i j l).add (gd j i l)).sub (gd l i j)))).div_const 2
  convert h using 1
  simp only [Pi.sub_apply,Pi.add_apply,Finset.sum_add_distrib,add_div]

/-- Clock, shift and the auxiliary cocharacter in the stated three-dimensional
representation of SU(3). -/
def zeta := Complex.exp (2 * Real.pi * Complex.I / 3)
def clock : Matrix (Fin 3) (Fin 3) ℂ := Matrix.diagonal ![1,zeta,zeta^2]
def cycle : Matrix (Fin 3) (Fin 3) ℂ := !![0,0,1;1,0,0;0,1,0]

theorem clock_shift : clock * cycle = zeta • (cycle * clock) := by
  have hw : zeta^3 = 1 := (Complex.isPrimitiveRoot_exp 3 (by decide)).pow_eq_one
  ext i j
  simp only [Matrix.smul_apply,smul_eq_mul,Matrix.mul_apply]
  fin_cases i <;> fin_cases j <;>
    norm_num [clock,cycle,Fin.sum_univ_succ,Matrix.diagonal_apply,←pow_succ,hw]
  all_goals ring_nf
  all_goals simp [hw]

/-- The first W-trivial arm of the 27 is a matrix. A zero-v-momentum
colour must commute with the actual shift S. Exactly three coefficients
survive, the entries of a circulant matrix. -/
def colour (a b c : ℂ) : Matrix (Fin 3) (Fin 3) ℂ := !![a,c,b; b,a,c; c,b,a]

theorem colour_zero_v (M : Matrix (Fin 3) (Fin 3) ℂ) :
    M*cycle = cycle*M ↔ M = colour (M 0 0) (M 1 0) (M 2 0) := by
  have hs (N : Matrix (Fin 3) (Fin 3) ℂ) (h : N*cycle = cycle*N) (i j : Fin 3) :=
    congrArg (fun M : Matrix (Fin 3) (Fin 3) ℂ => M i j) h
  constructor
  · intro h
    have h00 := hs M h 0 0
    have h01 := hs M h 0 1
    have h10 := hs M h 1 0
    have h11 := hs M h 1 1
    have h20 := hs M h 2 0
    have h21 := hs M h 2 1
    simp [cycle,Matrix.mul_apply,Fin.sum_univ_succ] at h00 h01 h10 h11 h20 h21
    ext i j; fin_cases i <;> fin_cases j <;>
      simp [colour] <;> solve_by_elim (maxDepth := 4) [Eq.trans]
  · intro h
    conv_lhs => rw [h]
    conv_rhs => rw [h]
    ext i j; fin_cases i <;> fin_cases j <;> simp [colour,cycle,Matrix.mul_apply,Fin.sum_univ_succ]

/-- The three surviving colours transform with the three clock eigenphases
in the u direction. The positive transpose exchanges S and S². -/
theorem colour_holonomy (a b c : ℂ) :
    clock*colour a b c = colour a (zeta*b) (zeta^2*c)*clock ∧
    (colour a b c).transpose = colour a c b := by
  have hw : zeta^3 = 1 := (Complex.isPrimitiveRoot_exp 3 (by decide)).pow_eq_one
  constructor
  · ext i j; fin_cases i <;> fin_cases j <;>
      simp [clock,colour,Matrix.mul_apply,Matrix.diagonal_apply] <;>
      ring_nf <;> simp [hw,show zeta^4=zeta by rw [pow_succ,hw,one_mul]]
  · ext i j; fin_cases i <;> fin_cases j <;> rfl

/-- Unfold the order-three colour cycle with magnetic charge −2/3. Its
third iterate gives the degree-two gluing in the scalar lowering equation. -/
theorem colour_unfold (a : Fin 3 → ℝ → ℝ → ℂ)
    (hx : ∀ j x u, a j (x+1) u = Complex.exp (-4*Real.pi*Complex.I*u/3) * a (j+1) x u)
    (x u : ℝ) : a 0 (x+3) u = Complex.exp (-4*Real.pi*Complex.I*u) * a 0 x u := by
  have hz : x+3 = ((x+1)+1)+1 := by ring
  rw [hz,hx,hx,hx]
  simp only [show ((0:Fin 3)+1+1+1) = 0 by decide,←mul_assoc,←Complex.exp_add]
  congr 2; ring

def cocharge : Fin 3 → ℝ := ![1/3,1/3,-2/3]

theorem auxiliary_period (a : ℝ) :
    (2*(2*Real.pi)^2)/(8*Real.pi^2) * a * (∑ i, cocharge i ^ 2) = 2*a/3 := by
  norm_num [cocharge,Fin.sum_univ_succ]
  field_simp [Real.pi_ne_zero]
  ring

def rotor (σ : ℝ) : ℂ := Complex.exp (-((2*Real.pi*σ:ℝ):ℂ)*Complex.I)
private theorem rotor_factor (σ : ℝ) : (rotor σ-1)^2/(rotor σ) = -4*((Real.sin (Real.pi*σ):ℝ):ℂ)^2 := by
  let k := Real.pi*σ
  let θ : ℂ := (2*k:ℝ)
  have hn : rotor σ ≠ 0 := Complex.exp_ne_zero _
  have hconj : (rotor σ)⁻¹ = Complex.exp (θ*Complex.I) := by
    unfold rotor; rw [←Complex.exp_neg]; congr 1
    dsimp [θ,k]; push_cast; ring
  have hrot : rotor σ = Complex.exp (-(θ*Complex.I)) := by
    unfold rotor; congr 1; dsimp [θ,k]; push_cast; ring
  calc
    (rotor σ-1)^2/(rotor σ) = rotor σ + (rotor σ)⁻¹ - 2 := by field_simp; ring
    _ = _ := by
      rw [hconj,hrot,←neg_mul,Complex.exp_mul_I,Complex.exp_mul_I, Complex.cos_neg,Complex.sin_neg]
      change _ = -4*((Real.sin k:ℝ):ℂ)^2
      dsimp only [θ]
      rw [←Complex.ofReal_cos,←Complex.ofReal_sin,Real.cos_two_mul]
      push_cast
      have he := congrArg (Complex.ofReal) (Real.sin_sq_add_cos_sq k)
      push_cast at he
      linear_combination 4*he

def projectorOffDiagonal (a b : ℂ) : Matrix (Fin 3) (Fin 3) ℂ := !![0,a,0;b,0,0;0,0,0]

/-- The actual projector-trace integrand in the instantaneous n,n_perp,e₂
frame. Its two projector derivatives have off-diagonal entries −iκsc,+iκsc
and f',f', with κ=2π/3, s=sin(f), c=cos(f). -/
theorem flat_trace (σ f f' : ℝ) :
    let w := rotor σ
    let κ : ℂ := 2*Real.pi/3
    let sc : ℂ := (Real.sin f)*(Real.cos f)
    let Lu := projectorOffDiagonal ((w-1)/w*(-Complex.I*κ*sc)) ((w-1)*(Complex.I*κ*sc))
    let Lv := projectorOffDiagonal ((w-1)/w*f') ((w-1)*f')
    let Lσ := (2*Real.pi*Complex.I) • Matrix.diagonal ![-2/3,1/3,1/3]
    (-1/(8*(Real.pi:ℂ)^2)) * (Lσ*(Lu*Lv-Lv*Lu)).trace =
      -(2/3:ℂ) * (2*sc*f') * ((Real.sin (Real.pi*σ):ℝ):ℂ)^2 := by
  dsimp only
  calc
    _ = (1/3:ℂ) * (Real.sin f) * (Real.cos f) * f' * ((rotor σ-1)^2/rotor σ) := by
      simp only [projectorOffDiagonal,Matrix.trace,Fin.sum_univ_succ]
      norm_num
      field_simp [Complex.ofReal_ne_zero.mpr Real.pi_ne_zero,show rotor σ ≠ 0 from Complex.exp_ne_zero _]
      ring_nf
      simp [Complex.I_sq]
    _ = _ := by rw [rotor_factor]; ring

/-- Integrate the physical flat-field density after the projector trace
has been reduced to the derivative of sin²(f). The phase ansatz may use any
differentiable interpolation whose derivative is continuous. -/
theorem physical_flat_integral (f g : ℝ → ℝ) (h₀ : f 0 = 0) (h₁ : f 1 = Real.pi/2)
    (hd : ∀ x, HasDerivAt (fun v => (Real.sin (f v))^2) (g x) x) (hc : Continuous g) :
    -(2/3:ℝ)*(∫ _ in (0:ℝ)..1, (1:ℝ))*(∫ v in (0:ℝ)..1, g v)*
      (∫ σ in (0:ℝ)..1, (Real.sin (Real.pi*σ))^2) = -1/3 := by
  have hv := intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => hd x) (hc.intervalIntegrable 0 1)
  simp [h₀,h₁] at hv
  have hs : (∫ σ in (0:ℝ)..1, (Real.sin (Real.pi*σ))^2) = 1/2 := by
    let F (x : ℝ) := x/2 - Real.sin (2*Real.pi*x)/(4*Real.pi)
    have hF (x : ℝ) : HasDerivAt F ((Real.sin (Real.pi*x))^2) x := by
      convert ((hasDerivAt_id' x).div_const 2).sub
        ((((hasDerivAt_id' x).const_mul (2*Real.pi)).sin).div_const (4*Real.pi)) using 1
      simp only [mul_one]
      rw [mul_assoc 2, Real.cos_two_mul]
      field_simp [Real.pi_ne_zero]
      nlinarith [Real.sin_sq_add_cos_sq (Real.pi*x), Real.pi_pos]
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => hF x) (Continuous.intervalIntegrable (by fun_prop) 0 1)]
    simp [F,Real.sin_two_pi]
  rw [hv,hs]; norm_num

/-- A real lift of a period modulo one. -/
def samePeriod (p q : ℝ) := ∃ m : ℤ, p = q + m

theorem flat_period_nonzero : samePeriod (2/3) (-1/3) ∧ ¬samePeriod (2/3) 0 := by
  refine ⟨⟨1,by norm_num⟩,?_⟩
  rintro ⟨m,hm⟩
  have h₁ : (0:ℤ) < m := by exact_mod_cast (show (0:ℝ) < m by linarith)
  have h₂ : m < (1:ℤ) := by exact_mod_cast (show (m:ℝ) < 1 by linarith)
  omega

/-- The doubled and tripled covers fix the smaller-cycle phase uniquely. -/
theorem small_period (h : ℝ) :
    samePeriod (2*h) (-1/3) ∧ samePeriod (3*h) (1/2) ↔ samePeriod h (-1/6) := by
  constructor
  · rintro ⟨⟨m,hm⟩,n,hn⟩
    exact ⟨n-m+1,by push_cast; linarith⟩
  · rintro ⟨m,hm⟩
    exact ⟨⟨2*m,by push_cast; linarith⟩,⟨3*m-1,by push_cast; linarith⟩⟩

/-- The two chain pairings jointly select the step eight of the fixed-flux
branch, using the computed periods on the generic and smaller cycles. -/
theorem fixed_flux_branch (p : ℝ) :
    samePeriod ((-8+p)/4) (-1/3) ∧ samePeriod ((-8+p)/8) (-1/6) ↔
      ∃ m : ℤ, p = 20/3 + 8*m := by
  constructor
  · rintro ⟨_,m,hm⟩; exact ⟨m,by linarith⟩
  · rintro ⟨m,rfl⟩
    exact ⟨⟨2*m,by push_cast; ring⟩,⟨m,by ring⟩⟩

end OM5.PhysicalWall
