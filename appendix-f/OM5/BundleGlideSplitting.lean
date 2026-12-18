module
public import OM5.BundleGlideQuotient

/-! Every compatible representation of the central quotient has an
honest product lift with the adjusted u and v faces, for each choice of
preimage of the half-turn. The magnetic trace rules out central
defects in the reversal relations. -/
@[expose] public noncomputable section
namespace OM5.BundleGlide
open BundleMapping BundleHolonomy Matrix
open BundleDeterminantLift (circle)

private theorem diagonal_phases (m : SU) (h : (m:M)=diagonal (fun i=>(m:M) i i)) :
    (m:M)=diagonal (fun i=>circle (principalTurn ((m:M) i i))) := by
  apply h.trans
  apply congrArg diagonal
  funext i
  have z := mem_unitaryGroup_iff.mp (mem_specialUnitaryGroup_iff.mp m.property).1
  rw [h,star_eq_conjTranspose,diagonal_conjTranspose,diagonal_mul_diagonal] at z
  have zz:=congrFun (congrFun z i) i
  simp only [diagonal_apply_eq,one_apply_eq] at zz
  change (m:M) i i*star ((m:M) i i)=1 at zz
  have n := congrArg norm zz
  simp only [norm_mul,norm_star,norm_one] at n
  exact (circle_principal (by nlinarith [norm_nonneg ((m:M) i i)])).symm

private def liftable (r : Deck→*Joint) (d : Deck→*M) : Subgroup Deck where
  carrier := {g | ∃l : Lift,project l=r g ∧ (l.1:M)=d g}
  one_mem' := ⟨1,by rw [map_one,map_one],by rw [map_one];rfl⟩
  mul_mem' := by
    rintro g h ⟨a,ha,ma⟩ ⟨b,hb,mb⟩
    exact ⟨a*b,by rw [map_mul,ha,hb,map_mul],by change (a.1:M)*(b.1:M)=_;rw [ma,mb,map_mul]⟩
  inv_mem' := by
    rintro g ⟨a,ha,ma⟩
    refine ⟨a⁻¹,by rw [map_inv,ha,map_inv],?_⟩
    have right : d g*d (g⁻¹)=1 := by rw [←map_mul,mul_inv_cancel,map_one]
    have left : ((a.1⁻¹:SU):M)*d g=1 := by rw [←ma];exact congrArg Subtype.val (inv_mul_cancel a.1)
    calc
      ((a.1⁻¹:SU):M)=((a.1⁻¹:SU):M)*(d g*d (g⁻¹)) := by rw [right,mul_one]
      _=d (g⁻¹) := by rw [←mul_assoc,left,one_mul]

private theorem has_lifts (r : Deck→*Joint) (d : Deck→*M) (a b t : Lift)
    (ru : r forwardU=project a) (rv : r vAxis=project b) (rt : r halfTurn=project t)
    (mu : (a.1:M)=d forwardU) (mv : (b.1:M)=d vAxis) (mt : (t.1:M)=d halfTurn) :
    ∀g, ∃l : Lift, project l=r g ∧ (l.1:M)=d g := by
  let S:=liftable r d
  have u : forwardU∈S:=⟨a,ru.symm,mu⟩
  have v : vAxis∈S:=⟨b,rv.symm,mv⟩
  have s : halfTurn∈S:=⟨t,rt.symm,mt⟩
  intro g
  change g∈S
  rw [word_decomposition g]
  exact S.mul_mem (S.mul_mem (S.zpow_mem u _) (S.zpow_mem v _)) (S.zpow_mem s _)

private theorem lift_eq {a b : Lift} (h : project a=project b) (m : (a.1:M)=(b.1:M)) : a=b :=
  magnetic_faithful h (Subtype.ext m)

/-- No splitting or individual magnetic/electric half-glide is an
assumption. The only prescribed inputs are the two adjusted fibre
holonomies in the central quotient. -/
theorem split_any_half_lift (r : Deck→*Joint) (a b t : Lift)
    (ru : r forwardU=project a) (rv : r vAxis=project b) (rt : r halfTurn=project t)
    (au : (a.1:M)=uSign) (bv : (b.1:M)=vSign) :
    ∃l : Deck→*Lift, project.comp l=r ∧ l forwardU=a ∧ l vAxis=b ∧ l halfTurn=t := by
  let θ := fun i=>principalTurn ((t.1:M) i i)
  let d := split θ
  have mu : (a.1:M)=d forwardU:=au.trans (split_axes θ).1.symm
  have mv : (b.1:M)=d vAxis:=bv.trans (split_axes θ).2.1.symm
  have mt : (t.1:M)=d halfTurn:=(diagonal_phases _ (half_lift_diagonal r a b t ru rv rt au bv)).trans
    (split_axes θ).2.2.symm
  choose f pf mf using has_lifts r d a b t ru rv rt mu mv mt
  let l : Deck→*Lift :=
    { toFun := f
      map_one' := lift_eq (by rw [pf,map_one,map_one]) (by rw [mf,map_one];rfl)
      map_mul' := fun x y=>lift_eq (by rw [pf,map_mul,map_mul,pf,pf])
        (by change (↑(f (x*y)).1:M)=(↑(f x).1:M)*(↑(f y).1:M);rw [mf,mf,mf,map_mul]) }
  exact ⟨l,MonoidHom.ext pf,
      lift_eq ((pf _).trans ru) ((mf _).trans mu.symm),
      lift_eq ((pf _).trans rv) ((mf _).trans mv.symm),
      lift_eq ((pf _).trans rt) ((mf _).trans mt.symm)⟩

theorem joint_splits (r : Deck→*Joint) (a b : Lift)
    (ru : r forwardU=project a) (rv : r vAxis=project b) (au : (a.1:M)=uSign) (bv : (b.1:M)=vSign) :
    ∃l : Deck→*Lift, project.comp l=r ∧ l forwardU=a ∧ l vAxis=b := by
  obtain ⟨t,rt⟩:=QuotientGroup.mk_surjective (r halfTurn)
  obtain ⟨l,hl,lu,lv,_⟩:=split_any_half_lift r a b t ru rv rt.symm au bv
  exact ⟨l,hl,lu,lv⟩

end OM5.BundleGlide
