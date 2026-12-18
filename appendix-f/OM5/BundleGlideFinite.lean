module
public import OM5.BundleGlideUniversal
public import OM5.BundleCanonicalFinite

/-! All compatible wall representations factor through the same
finite deck quotient. Every fibre generator has order dividing six;
the half-turn has order dividing twelve because its square is the
prescribed full return. -/
@[expose] public noncomputable section
namespace OM5.BundleGlide
open BundleMapping BundleHolonomy Matrix
open BundleCanonical (Residue proj rep proj_mul proj_rep)

private theorem sign_squares : uMatrix^2=1 ∧ vMatrix^2=1 := by
  constructor <;> apply Subtype.ext
  · change uSign^2=1
    ext i j;fin_cases i <;> fin_cases j <;> norm_num [uSign,diagonal_pow,diagonal_apply,one_apply]
  · change vSign^2=1
    ext i j;fin_cases i <;> fin_cases j <;> norm_num [vSign,diagonal_pow,diagonal_apply,one_apply]

private theorem six {A : Type*} [Group A] (a : A) (h : a^2=1 ∨ a^3=1) : a^6=1 := by
  rcases h with h|h
  · rw [show 6=2*3 by decide,pow_mul,h,one_pow]
  · rw [show 6=3*2 by decide,pow_mul,h,one_pow]

theorem lift_orders : uLift^6=1 ∧ vLift^6=1 ∧ fullLift^6=1 := by
  have s : S^3=1 := Subtype.ext shift_data.1
  have vs : sv^3=1 := funext fun _=>s
  have ws : wz^3=1 := by
    funext i;change (wz i)^3=1
    fin_cases i <;> simp [wz,Z_order.1]
  have wc : clockInFrame^3=1 := by rw [clockInFrame,conj_pow,generic_clock_cube,mul_one,mul_inv_cancel]
  have kind (a : Triple) (h : a^3=1) : (mapH a)^3=1 := by
    change (QuotientGroup.mk' centralSubgroup a)^3=1;rw [←map_pow,h,map_one]
  exact ⟨Prod.ext (six _ (Or.inl sign_squares.1)) (six _ (Or.inr wc)),
    Prod.ext (six _ (Or.inl sign_squares.2)) (six _ (Or.inr (kind _ vs))),
    Prod.ext (six _ (Or.inl sign_squares.2)) (six _ (Or.inr (kind _ ws)))⟩

private theorem reduce_power {A : Type*} [Group A] {a : A} (e : a^12=1) {m n : ℤ}
    (h : (m:ZMod 12)=(n:ZMod 12)) : a^m=a^n := by
  have eq:=(ZMod.intCast_eq_intCast_iff' m n 12).mp h
  rw [zpow_eq_zpow_emod' m e,zpow_eq_zpow_emod' n e]
  exact congrArg _ (show m%12=n%12 by omega)

private theorem finite_of_orders {G : Type*} [Group G] (r : Deck→*G)
    (u : (r forwardU)^12=1) (v : (r vAxis)^12=1) (s : (r halfTurn)^12=1) :
    ∃!f : Residue→*G,f.comp BundleCanonical.project=r := by
  have word (g : Deck) : r g=r forwardU^g.u*r vAxis^g.v*r halfTurn^g.s := by
    conv_lhs=> rw [word_decomposition g];simp only [map_mul,map_zpow]
  have descent {g h : Deck} (eq : proj g=proj h) : r g=r h := by
    rw [word g,word h,reduce_power u (congrArg Residue.u eq),reduce_power v (congrArg Residue.v eq),
      reduce_power s (congrArg Residue.s eq)]
  let f : Residue→*G :=
    { toFun z:=r (rep z)
      map_one' := (descent (h:=1) (proj_rep _)).trans (map_one _)
      map_mul' := fun a b=>by rw [←map_mul];apply descent;rw [proj_rep,proj_mul,proj_rep,proj_rep] }
  refine ⟨f,MonoidHom.ext (fun g=>descent (proj_rep (proj g))),?_⟩
  rintro p hp
  ext a
  calc
    p a=p (proj (rep a)) := by rw [proj_rep]
    _=r (rep a) := DFunLike.congr_fun hp _
    _=f a := rfl

/-- A single finite group works for every admissible lift, independently
of which half-turn extension realizes the three stated faces. -/
theorem finite_manuscript_lift (r : Deck→*Joint) (h : fullFaces r) :
    ∃!f : Residue→*Lift,f.comp BundleCanonical.project=manuscriptLift r h := by
  let l:=manuscriptLift r h
  obtain ⟨_,lu,lv,ls⟩:=lift_faces r h
  apply finite_of_orders
  · rw [lu,show 12=6*2 by decide,pow_mul,lift_orders.1,one_pow]
  · rw [lv,show 12=6*2 by decide,pow_mul,lift_orders.2.1,one_pow]
  · rw [show 12=2*6 by decide,pow_mul,←map_pow,deck_full_turn,ls,lift_orders.2.2]

theorem finite_wall (r : Deck→*Joint) (h : fullFaces r) :
    ∃!f : Residue→*Joint,f.comp BundleCanonical.project=r := by
  obtain ⟨f,hf,_⟩:=finite_manuscript_lift r h
  have all := (lift_faces r h).1
  refine ⟨project.comp f,?_,?_⟩
  · change (project.comp f).comp BundleCanonical.project=r
    rw [MonoidHom.comp_assoc,hf,all]
  · rintro t ht;ext a
    have g : r (rep a)=project (f a) := by
      have t := DFunLike.congr_fun hf (rep a)
      change f (proj (rep a))=manuscriptLift r h (rep a) at t
      rw [proj_rep] at t
      exact (DFunLike.congr_fun all (rep a)).symm.trans (congrArg project t.symm)
    calc
      t a=t (proj (rep a)) := by rw [proj_rep]
      _=r (rep a) := DFunLike.congr_fun ht _
      _=(project.comp f) a := g

end OM5.BundleGlide
