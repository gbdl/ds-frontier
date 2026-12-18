module
public import OM5.BundleGlidePeriod
/-! The four-block model, after quotienting the three electric blocks
by their diagonal centre, still has one joint order-three identification.
An equal quotient lift is uniquely determined by its magnetic component.
For the magnetic fibre signs, the trace detects this centre even before
the exact return matrix is known. -/
@[expose] public noncomputable section
namespace OM5.BundleGlide
open BundleMapping BundleHolonomy Matrix PhysicalWall

abbrev Lift := SU × H
def electricCentre : Triple := ![1,Z,Z^2]
def jointCentre : Lift := (Z,mapH electricCentre)
def jointKernel := Subgroup.zpowers jointCentre

private theorem central_electric (a : H) : Commute (mapH electricCentre) a := by
  obtain ⟨t,rfl⟩:=QuotientGroup.mk_surjective a
  apply Commute.map (f:=QuotientGroup.mk' centralSubgroup)
  show electricCentre*t=t*electricCentre
  funext i
  fin_cases i
  · exact (one_mul _).trans (mul_one _).symm
  · exact (Z_central _).eq
  · exact ((Z_central _).pow_left 2).eq

instance : jointKernel.Normal := Subgroup.normal_of_le_center <| by
  apply Subgroup.zpowers_le.mpr
  apply Subgroup.mem_center_iff.mpr
  intro g
  exact Prod.ext (Z_central _).eq.symm (central_electric _).eq.symm

abbrev Joint := Lift ⧸ jointKernel
def project : Lift→*Joint := QuotientGroup.mk' jointKernel

theorem centre_cube : jointCentre^3=1 := by
  have e : electricCentre^3=1 := by
    funext i;change (electricCentre i)^3=1
    fin_cases i <;> simp [electricCentre,Z_order.1]
    rw [←pow_mul,show 2*3=3*2 by rfl,pow_mul,Z_order.1,one_pow]
  exact Prod.ext Z_order.1 <| by
    change (QuotientGroup.mk' centralSubgroup electricCentre)^3=1
    rw [←map_pow,e,map_one]

private theorem kernel_power {a b : Lift} (h : project a=project b) :
    ∃k:Fin 3, a=jointCentre^k.val*b := by
  obtain ⟨n,e⟩ := QuotientGroup.eq_iff_div_mem.mp h
  let k : Fin 3 := ⟨(n%3).toNat,by omega⟩
  have hn : (k.val:ℤ)= n % 3 := by dsimp [k];omega
  have he : jointCentre ^ n=jointCentre ^ k.val := by
    rw [zpow_eq_zpow_emod' n centre_cube,←zpow_natCast,hn];rfl
  change jointCentre^n=a/b at e
  exact ⟨k,by rw [←he,e,div_mul_cancel]⟩

theorem magnetic_faithful {a b : Lift} (h : project a=project b) (mag : a.1=b.1) : a=b := by
  obtain ⟨k,eq⟩:=kernel_power h
  have power : Z^k.val=1 := by
    have e:=congrArg Prod.fst eq
    change a.1=Z^k.val*b.1 at e
    exact (mul_right_cancel (e.symm.trans (mag.trans (one_mul _).symm)))
  have s : Z^2≠1 := by
    intro h
    have thr:=Z_order.1
    rw [pow_succ,h,one_mul] at thr
    exact Z_order.2 thr
  fin_cases k
  · simpa using eq
  · exact False.elim (Z_order.2 (by simpa using power))
  · exact False.elim (s power)

theorem trace_faithful {a b : Lift} (h : project a=project b)
    (eqtr : (a.1:M).trace=(b.1:M).trace) (nz : (b.1:M).trace≠0) : a=b := by
  obtain ⟨k,eq⟩:=kernel_power h
  have e:=congrArg (fun t:Lift=>(t.1:M).trace) eq
  change (a.1:M).trace=(((Z:M)^k.val)*(b.1:M)).trace at e
  rw [Z_scalar,smul_pow,one_pow,smul_mul,one_mul,trace_smul,smul_eq_mul,eqtr] at e
  have one : zeta^k.val=1 := (mul_right_cancel₀ nz (e.symm.trans (one_mul _).symm))
  have bad : zeta^2≠1 := by
    intro zz
    have z:=zeta_root.pow_eq_one
    rw [pow_succ,zz,one_mul] at z
    exact zeta_root.ne_one (by decide) z
  fin_cases k
  · simpa using eq
  · exact False.elim (zeta_root.ne_one (by decide) (by simpa using one))
  · exact False.elim (bad one)

private theorem conjugate_trace (t a : SU) :
    ((t*a*t⁻¹ : SU):M).trace=(a:M).trace := by
  change ((t:M)*(a:M)*((t⁻¹:SU):M)).trace=_
  have cancel : ((t⁻¹:SU):M)*(t:M)=1 := congrArg Subtype.val (inv_mul_cancel t)
  rw [trace_mul_cycle,cancel,one_mul]

private theorem inverse_fibre {a : Lift} {s : M} (val : (a.1:M)=s) (sq : s*s=1) :
    (a⁻¹.1 : SU)=a.1 := by
  have ss : a.1*a.1=1 := Subtype.ext (by change (a.1:M)*(a.1:M)=1;rw [val,sq])
  exact inv_eq_of_mul_eq_one_right ss

private theorem reverse_lift (r : Deck→*Joint) (a t : Lift) (x : Deck) (rt : r halfTurn=project t)
    (rx : r x=project a) (rev : halfTurn*x=x⁻¹*halfTurn) (s : M) (val : (a.1:M)=s)
    (sq : s*s=1) (nz : s.trace≠0) : t*a*t⁻¹=a⁻¹ := by
  have d : halfTurn*x*halfTurn⁻¹=x⁻¹ := by rw [rev,mul_assoc,mul_inv_cancel,mul_one]
  have q := congrArg r d
  simp only [map_mul,map_inv,rt,rx] at q
  have i:=inverse_fibre val sq
  apply trace_faithful (by simpa only [map_mul,map_inv] using q)
  · change ((t.1*a.1*t.1⁻¹:SU):M).trace=((a.1⁻¹:SU):M).trace
    rw [conjugate_trace,show a.1⁻¹=a.1 from i]
  · change ((a.1⁻¹:SU):M).trace≠0
    rwa [show a.1⁻¹=a.1 from i,val]

theorem half_lift_diagonal (r : Deck→*Joint) (a b t : Lift)
    (ru : r forwardU=project a) (rv : r vAxis=project b) (rt : r halfTurn=project t)
    (au : (a.1:M)=uSign) (bv : (b.1:M)=vSign) :
    (t.1:M)=diagonal (fun i=>(t.1:M) i i) := by
  have sq : uSign*uSign=1 ∧ vSign*vSign=1 := by
    constructor <;> ext i j <;> fin_cases i <;> fin_cases j <;> norm_num [uSign,vSign,diagonal_mul_diagonal,diagonal_apply,one_apply]
  have nz : uSign.trace≠0 ∧ vSign.trace≠0 := by
    constructor <;> norm_num [uSign,vSign,trace,Fin.sum_univ_succ]
  have comm (a : Lift) {s : M} (v : (a.1:M)=s) (ss : s*s=1) (rev : t*a*t⁻¹=a⁻¹) : (t.1:M)*s=s*(t.1:M) := by
    have e := congrArg Prod.fst rev
    change t.1*a.1*t.1⁻¹=a.1⁻¹ at e
    rw [show a.1⁻¹=a.1 from inverse_fibre v ss] at e
    rw [mul_inv_eq_iff_eq_mul] at e
    rw [←v];exact congrArg Subtype.val e
  exact joint_centralizer _ (comm a au sq.1 (reverse_lift r _ _ _ rt ru deck_reversals.1 _ au sq.1 nz.1))
    (comm b bv sq.2 (reverse_lift r _ _ _ rt rv deck_reversals.2 _ bv sq.2 nz.2))

end OM5.BundleGlide
