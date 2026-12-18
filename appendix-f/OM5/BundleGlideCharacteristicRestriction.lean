module
public import OM5.BundleGlideCharacteristicPeriods

/-! Pull the ordinary product-level and Whitney restriction identities
back to the finite threefold cover. These are identities of integral
degree-four classes, independent of the wall, with arbitrary integral
changes of cocycle representative. -/
@[expose] public noncomputable section
namespace OM5.BundleGlide
open BundleMapping BundleHolonomy
open BundleCanonical (Residue proj rep proj_rep δ₃ δ₄)

abbrev Level (G : Type*) := G→G→G→G→ℤ
abbrev Correction (G : Type*) := G→G→G→ℤ

def closing {G : Type*} [Group G] (K : Level G) := ∀a b c d e,δ₄ K a b c d e=0
def normalize4 {G : Type*} [Group G] (K : Level G) :=
  (∀a b c,K a 1 b c=0) ∧ (∀a b c,K a b 1 c=0) ∧ (∀a b c,K a b c 1=0)

def restrict4 {G H : Type*} [Group G] [Group H] (f : G→*H) (K : Level H) : Level G :=
  fun a b c d=>K (f a) (f b) (f c) (f d)

def finiteProduct (r : Deck→*Joint) (h : fullFaces r) : Residue→*Lift :=
  (finite_manuscript_lift r h).exists.choose

theorem product_pull (r : Deck→*Joint) (h : fullFaces r) (g : Deck) :
    finiteProduct r h (proj g)=manuscriptLift r h g :=
  DFunLike.congr_fun (finite_manuscript_lift r h).exists.choose_spec g

def finiteElectric (r : Deck→*Joint) (h : fullFaces r) : Residue→*H :=
  (MonoidHom.snd _ _).comp (finiteProduct r h)

theorem electric_cover_reduction (r : Deck→*Joint) (h : fullFaces r) (a : Residue) :
    finiteElectric r h (finiteCover a)=finiteElectric r h (finiteKlein a) := by
  change (finiteProduct r h (finiteCover a)).2=(finiteProduct r h (finiteKlein a)).2
  rw [←proj_rep a,←cover_proj,←klein_proj,product_pull,product_pull]
  exact (cover_factors r h).2 (rep a)

def eigenC1 (i : Fin 3) (a b : SU) : ℤ :=
  ⌊principalTurn ((a:M) i i)+principalTurn ((b:M) i i)-principalTurn (((a*b:SU):M) i i)⌋

def diagonalC2 (a b c d : SU) : ℤ :=
  eigenC1 0 a b*eigenC1 1 c d+eigenC1 0 a b*eigenC1 2 c d+eigenC1 1 a b*eigenC1 2 c d

/-- Ordinary cohomology statements only. The first identity is on the
whole product group. The second is the Whitney sum identity on diagonal
magnetic SU(3) matrices. The normalization and orientation are explicit. -/
def productClass (K : Level Joint) (C : Level SU) (E : Level H) (negative : Bool) (P : Correction Lift) :=
  ∀a b c d : Lift, K (project a) (project b) (project c) (project d)=
    positiveOrNegative negative*C a.1 b.1 c.1 d.1+E a.2 b.2 c.2 d.2+δ₃ P a b c d

def diagSU (a : SU) := (a:M)=Matrix.diagonal fun i=>(a:M) i i

def whitneyClass (C : Level SU) (W : Correction SU) :=
  ∀a b c d,diagSU a→diagSU b→diagSU c→diagSU d→C a b c d=diagonalC2 a b c d+δ₃ W a b c d

def restrictedJoint (r : Deck→*Joint) (h : fullFaces r) (K : Level Joint) : Level Residue :=
  restrict4 (project.comp (finiteProduct r h)) K

theorem pull_is_integral_restriction (r : Deck→*Joint) (h : fullFaces r)
    (K : Level Joint) (C : Level SU) (E : Level H) (negative : Bool)
    (P : Correction Lift) (W : Correction SU) (product : productClass K C E negative P)
    (whitneyLaw : whitneyClass C W) :
    ∃J,integralRestriction (restrictedJoint r h K) (restrict4 (finiteElectric r h) E)
      negative (finiteMag r h) J := by
  let l := (finiteProduct r h).comp finiteCover
  let m := (MonoidHom.fst SU H).comp l
  let s := positiveOrNegative negative
  let mag := finiteMag r h
  have diag (a : Residue) : diagSU (m a) := by
    obtain ⟨hu,hv⟩:=finiteMag_axes r h
    have cl:=magnetic_classification (mag.comp BundleCanonical.project) hu hv
    have atA:=DFunLike.congr_fun cl (rep a)
    change (↑(mag (proj (rep a))):M)=_ at atA
    rw [proj_rep] at atA
    change (↑(mag a):M)=Matrix.diagonal (fun j=>(mag a:M) j j)
    rw [atA]
    change Matrix.diagonal _=Matrix.diagonal (fun j=>Matrix.diagonal _ j j)
    simp only [Matrix.diagonal_apply_eq]
  have entries (i : Fin 3) (a b : Residue) : eigenC1 i (m a) (m b)=firstChern mag i a b := by
    unfold eigenC1 firstChern defect finiteLog
    rw [map_mul];rfl
  have target (a b c d : Residue) : diagonalC2 (m a) (m b) (m c) (m d)=whitney mag a b c d := by
    simp only [diagonalC2,entries,whitney]
  let J a b c:=P (l a) (l b) (l c)+s*W (m a) (m b) (m c)
  refine ⟨J,fun a b c d=>?_⟩
  change K (project (l a)) (project (l b)) (project (l c)) (project (l d))=
    s*whitney mag a b c d+E _ _ _ _+δ₃ J a b c d
  rw [product]
  change s*C (m a) (m b) (m c) (m d)+
    E (finiteElectric r h (finiteCover a)) (finiteElectric r h (finiteCover b))
      (finiteElectric r h (finiteCover c)) (finiteElectric r h (finiteCover d))+
    δ₃ P (l a) (l b) (l c) (l d)=_
  simp only [electric_cover_reduction,whitneyLaw _ _ _ _ (diag _) (diag _) (diag _) (diag _),target,δ₃,J,map_mul]
  ring

private theorem closed_restrict {G H : Type*} [Group G] [Group H] (f : G→*H) (K : Level H)
    (h : closing K) : closing (restrict4 f K) := by
  intro a b c d e
  simpa only [restrict4,δ₄,map_mul] using h (f a) (f b) (f c) (f d) (f e)

private theorem norm_restrict {G : Type*} [Group G] (f : Residue→*G) (K : Level G) (h : normalize4 K) :
    normalizedLevel (restrict4 f K) := by
  refine ⟨?_,?_,?_⟩ <;> intros <;> simp only [restrict4,map_one] <;>
    first | apply h.1 | apply h.2.1 | apply h.2.2

/-- Both periods from ordinary group characteristic classes satisfying
the product restriction and Whitney sum. The generic geometric input
compares two evaluations on the same boundary and its disk curvature.
No per-representation splitting identity or numerical phase is assumed. -/
theorem ordinary_class_wall (r : Deck→*Joint) (h : fullFaces r) (K : Level Joint) (C : Level SU) (E : Level H)
    (kc : closing K) (kn : normalize4 K) (ec : closing E) (en : normalize4 E)
    (negative : Bool) (P : Correction Lift) (W : Correction SU)
    (product : productClass K C E negative P) (whitneyLaw : whitneyClass C W)
    {I : BundleCycle.Cell 4→ℝ} (chi : BundleCycle.Character I)
    (curvature : I BundleCycle.disk=BundleFilling.fillingIntegral BundleFilling.taper)
    (boundary : torusCycle (finitePhase (restrictedJoint r h K))=chi.eval (BundleCycle.radialCycle 1)) :
    let phase := finitePhase (restrictedJoint r h K)
    torusCycle phase=↑(-(1/3:ℝ)) ∧ chain phase=↑(-(1/6:ℝ)) := by
  obtain ⟨J,v⟩:=pull_is_integral_restriction r h K C E negative P W product whitneyLaw
  exact integral_wall_periods r h _ _ (closed_restrict _ _ kc) (norm_restrict _ _ kn)
    (closed_restrict _ _ ec) (norm_restrict _ _ en) negative J v chi curvature boundary

end OM5.BundleGlide
