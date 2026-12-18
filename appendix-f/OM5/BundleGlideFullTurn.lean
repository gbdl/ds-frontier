module
public import OM5.BundleGlideSplitting

/-! The full mapping-circle Wilson line fixes the otherwise free
central lifting of its half-turn. The joint centre has exponent
three, so the required squaring on each fibre of the quotient is
invertible. All three full Wilson lines can be imposed at once. -/
@[expose] public noncomputable section
namespace OM5.BundleGlide
open BundleMapping BundleHolonomy PhysicalWall

private theorem central_comm (t : Lift) : Commute jointCentre t := by
  show jointCentre*t=t*jointCentre
  apply Prod.ext (Z_central _).eq
  obtain ⟨e,h⟩:=QuotientGroup.mk_surjective t.2
  change mapH electricCentre*t.2=t.2*mapH electricCentre
  rw [←h]
  apply congrArg (QuotientGroup.mk' centralSubgroup)
    (show electricCentre*e=e*electricCentre from funext (fun i=>by
      fin_cases i
      · exact (one_mul _).trans (mul_one _).symm
      · exact (Z_central _).eq
      · exact ((Z_central _).pow_left 2).eq))

private theorem kernel_cube {a b : Lift} (h : project a=project b) :
    ∃z : Lift, project z=1 ∧ z^3=1 ∧ (∀t,Commute z t) ∧ a=z*b := by
  obtain ⟨n,e⟩:=QuotientGroup.eq_iff_div_mem.mp h
  change jointCentre^n=a/b at e
  have p : project jointCentre=1 := (QuotientGroup.eq_one_iff _).mpr (Subgroup.mem_zpowers _)
  refine ⟨jointCentre^n,by rw [map_zpow,p,one_zpow],?_,fun t=>(central_comm t).zpow_left _,?_⟩
  · rw [←zpow_natCast,←zpow_mul,mul_comm n,zpow_mul]
    change (jointCentre^3)^n=1
    rw [show jointCentre^(3:ℤ)=1 by exact_mod_cast centre_cube,one_zpow]
  · rw [e,div_mul_cancel]

/-- Unique joint lift of a given half-return with the prescribed full
return, without inserting any half-glide matrix. -/
theorem square_root_lift (q : Joint) (s : Lift) (h : q^2=project s) :
    ∃!t : Lift,project t=q ∧ t^2=s := by
  obtain ⟨t,(ht : project t=q)⟩:=QuotientGroup.mk_surjective q
  have teq : project (t^2)=project s := by rw [map_pow,ht,h]
  obtain ⟨z,proj,cube,comm,eq⟩:=kernel_cube teq
  have corrected : (z*t)^2=s := by
    rw [(comm t).mul_pow,eq,←mul_assoc,←pow_succ,cube,one_mul]
  have val : project (z*t)=q := by rw [map_mul,proj,one_mul,ht]
  refine ⟨z*t,⟨val,corrected⟩,?_⟩
  rintro a ⟨qa,sa⟩
  obtain ⟨b,_,b3,bc,ba⟩:=kernel_cube (qa.trans val.symm)
  rw [ba,(bc _).mul_pow,corrected] at sa
  have b2 : b^2=1 := mul_right_cancel (sa.trans (one_mul _).symm)
  rw [pow_succ,b2,one_mul] at b3
  simpa [b3] using ba

theorem deck_full_turn : halfTurn^2=torusDeck 0 0 1 := by decide +kernel

/-- Given a representation of the joint quotient and its three full
faces, the lift fixing the adjusted u,v and the full σ face is unique. -/
theorem lift_full_faces (r : Deck→*Joint) (a b s : Lift)
    (ru : r forwardU=project a) (rv : r vAxis=project b)
    (rs : r (torusDeck 0 0 1)=project s) (au : (a.1:M)=uSign) (bv : (b.1:M)=vSign) :
    ∃!l : Deck→*Lift, project.comp l=r ∧ l forwardU=a ∧ l vAxis=b ∧ l (torusDeck 0 0 1)=s := by
  have square : (r halfTurn)^2=project s := by rw [←map_pow,deck_full_turn,rs]
  obtain ⟨t,⟨pt,st⟩,unq⟩:=square_root_lift _ _ square
  obtain ⟨l,pl,ul,vl,tl⟩:=split_any_half_lift r a b t ru rv pt.symm au bv
  refine ⟨l,⟨pl,ul,vl,by rw [←deck_full_turn,map_pow,tl,st]⟩,?_⟩
  rintro l' ⟨pl',ul',vl',sl'⟩
  apply representation_ext (ul'.trans ul.symm) (vl'.trans vl.symm)
  apply Eq.trans _ tl.symm
  apply unq
  refine ⟨DFunLike.congr_fun pl' halfTurn,?_⟩
  rw [←map_pow,deck_full_turn,sl']

end OM5.BundleGlide
