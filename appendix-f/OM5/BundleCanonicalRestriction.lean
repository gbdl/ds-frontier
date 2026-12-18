module
public import OM5.BundleCanonicalTriple

/-! A structural restriction criterion for the canonical E8 class. The
neutral reference representation can carry an arbitrary integral
characteristic cocycle. Its two cycle evaluations vanish before the
electric central twist and magnetic Whitney contributions are added. -/
@[expose] public noncomputable section
namespace OM5.BundleCanonical
open BundleMapping BundleHolonomy
set_option backward.isDefEq.respectTransparency false

private theorem wilson_three : mapH wz^(3:ℤ)=1 := by
  have w : wz^3=1 := by
    funext i;change wz i^3=1;fin_cases i
    · exact Z_order.1
    · exact one_pow _
    · exact one_pow _
  change mapH wz^(3:ℕ)=1
  change (QuotientGroup.mk' centralSubgroup wz)^(3:ℕ)=1
  rw [←map_pow,w,map_one]

theorem neutral_factors {g h : Deck} (eq : proj g=proj h) : neutralRep g=neutralRep h := by
  have s : (g.s:Colour)=(h.s:Colour) := thirds_respect (congrArg Residue.s eq)
  obtain ⟨k,hn⟩:=(ZMod.intCast_eq_intCast_iff_dvd_sub _ _ 3).mp s
  have e : h.s=g.s+3*k := by omega
  have w : wallRepresentation g=wallRepresentation h := congrArg mapH (same_words eq)
  change mapH wz^g.s*wallRepresentation g=mapH wz^h.s*wallRepresentation h
  rw [e,zpow_add,zpow_mul,wilson_three,one_zpow,mul_one,w]

def finiteNeutral : Residue→*H where
  toFun g := neutralRep (rep g)
  map_one' := by
    rw [neutral_factors (show proj (rep 1)=proj 1 from proj_rep _)]
    exact neutralRep.map_one
  map_mul' g h := by
    rw [←map_mul];apply neutral_factors;rw [proj_rep,proj_mul,proj_rep,proj_rep]

theorem neutral_pullback (g : Deck) : finiteNeutral (proj g)=neutralRep g := neutral_factors (proj_rep _)

def neutralClass (N : H→H→H→H→ℤ) (a b c d : Residue) := N (finiteNeutral a) (finiteNeutral b)
  (finiteNeutral c) (finiteNeutral d)

/-- This vanishing applies to every integral four-cocycle of the neutral
holonomy; no value or vanishing in the full finite-group cohomology is
assumed. Only the two cycle measurements are asserted to vanish. -/
theorem neutral_invisible (N : H→H→H→H→ℤ) (closed : ∀a b c d e,δ₄ N a b c d e=0)
    (norm : (∀a c d,N a 1 c d=0) ∧ (∀a b d,N a b 1 d=0) ∧ (∀a b c,N a b c 1=0)) :
    pairing (neutralClass N)%1728=0 := by
  let K:=neutralClass N
  have cl : ∀a b c d e,δ₄ K a b c d e=0 := by
    intro a b c d e;simpa only [K,neutralClass,δ₄,map_mul] using closed (finiteNeutral a) (finiteNeutral b) (finiteNeutral c) (finiteNeutral d) (finiteNeutral e)
  let T := fun g h k : Deck=>transgress K (proj g) (proj h) (proj k)
  have c : ∀g h k l,cob3 T g h k l=0 := by
    intro g h k l;simpa only [T,cob3,δ₃,proj_mul] using transgress_closed K cl (proj g) (proj h) (proj k) (proj l)
  have n₁ (g h k : Deck) (e : neutralRep g=1) : T g h k=0 := by
    simp [T,K,transgress,primitive,average,neutralClass,neutral_pullback,e,norm.1]
  have n₂ (g h k : Deck) (e : neutralRep h=1) : T g h k=0 := by
    simp [T,K,transgress,primitive,average,neutralClass,neutral_pullback,e,norm.2.1]
  have n₃ (g h k : Deck) (e : neutralRep k=1) : T g h k=0 := by
    simp [T,K,transgress,primitive,average,neutralClass,neutral_pullback,e,norm.2.2]
  have n : normalized T := ⟨fun h k=>n₁ 1 h k (map_one _),fun g k=>n₂ g 1 k (map_one _),fun g h=>n₃ g h 1 (map_one _)⟩
  have d:=double_degree _ c n;have t:=triple_degree _ c n
  have tor : torusCycle T=0 := by
    simp [torusCycle,n₁ _ _ _ neutral_generic_return,n₂ _ _ _ neutral_generic_return,n₃ _ _ _ neutral_generic_return]
  have tri : chain (fun g h k=>T (tripleU g) (tripleU h) (tripleU k))=0 := by
    simp [chain,n₁ _ _ _ neutral_cover_u,n₂ _ _ _ neutral_cover_u,n₃ _ _ _ neutral_cover_u]
  rw [tor] at d;rw [tri] at t
  have zero : chain T=0 := by calc
    _=3 • chain T-2 • chain T := by abel
    _=0 := by rw [←d,←t];simp
  change chain (fun g h k=>transgress K (proj g) (proj h) (proj k))=0 at zero
  rw [small_evaluation] at zero
  change (↑((pairing K:ℝ)/1728):Turns)=0 at zero
  obtain ⟨q,hq⟩:=(AddCircle.coe_eq_zero_iff 1).mp zero
  simp only [zsmul_eq_mul,mul_one] at hq
  have v : pairing K=1728*q := by exact_mod_cast (show (pairing K:ℝ)=1728*(q:ℝ) by linarith)
  change pairing K%1728=0;omega

/-- It suffices to identify the restriction of an external integral
four-cocycle with the mixed projective obstruction minus the magnetic
c₂, up to any neutral reference term and any integral coboundary.
The proof requires neither a flat-character comparison nor a numerical residue. -/
theorem physical_restriction (K : FourClass) (kc : ∀a b c d e,δ₄ K a b c d e=0) (kn : normalizedLast K)
    (N : H→H→H→H→ℤ) (nc : ∀a b c d e,δ₄ N a b c d e=0)
    (nn : (∀a c d,N a 1 c d=0) ∧ (∀a b d,N a b 1 d=0) ∧ (∀a b c,N a b c 1=0))
    (J : Residue→Residue→Residue→ℤ)
    (restriction : ∀a b c d,K a b c d=chernLevel (-1) a b c d+neutralClass N a b c d+δ₃ J a b c d) :
    let T:=fun g h k : Deck=>transgress K (proj g) (proj h) (proj k)
    torusCycle T=(↑(-(1/3:ℝ)):Turns) ∧ chain T=(↑(-(1/6:ℝ)):Turns) := by
  apply (level_test K kc kn).mpr
  let L : FourClass := fun a b c d=>chernLevel (-1) a b c d+neutralClass N a b c d
  have eq : K=fun a b c d=>L a b c d+δ₃ J a b c d := by funext a b c d;exact restriction ..
  rw [eq,cohomologous_pairing]
  have p : pairing L=pairing (chernLevel (-1))+pairing (neutralClass N) := by
    simp only [L,pairing,Finset.sum_add_distrib,chain];abel
  have z:=neutral_invisible N nc nn;have h:=chern_pairing;rw [p];omega

end OM5.BundleCanonical
