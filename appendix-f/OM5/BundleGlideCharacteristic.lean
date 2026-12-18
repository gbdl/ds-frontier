module
public import OM5.BundleGlideFinite
public import OM5.BundleCanonicalWall

/-! Integral first Chern classes of the three actual magnetic eigenlines
on the common finite wall group. Their inhomogeneous representatives are
the integer connecting cocycles of their principal logarithms. -/
@[expose] public noncomputable section
namespace OM5.BundleGlide
open BundleMapping BundleHolonomy
open BundleCanonical (Residue proj rep proj_rep proj_mul δ₃ δ₄)

def finiteCover : Residue→*Residue where
  toFun a := ⟨3*a.u,a.v,a.s⟩
  map_one' := by decide +kernel
  map_mul' := by
    intro a b;apply Residue.ext
    · change 3*(a.u+_ *b.u)=3*a.u+_*(3*b.u);ring
    · rfl
    · rfl

def finiteKlein : Residue→*Residue where
  toFun a := ⟨0,a.v,a.s⟩
  map_one' := by decide +kernel
  map_mul' := by
    intro a b;apply Residue.ext
    · change 0=0+(↑(sign a.s.val):ZMod 12)*0;simp
    · rfl
    · rfl

theorem cover_proj (g : Deck) : proj (tripleU g)=finiteCover (proj g) := by
  ext <;> simp [proj,tripleU,finiteCover]

theorem klein_proj (g : Deck) : proj (kleinProjection g)=finiteKlein (proj g) := rfl

def finiteMag (r : Deck→*Joint) (h : fullFaces r) : Residue→*U :=
  (((Matrix.specialUnitaryGroup (Fin 3) ℂ).inclusion (fun _ h=>(Matrix.mem_specialUnitaryGroup_iff.mp h).1)).comp
  ((MonoidHom.fst _ _).comp (finite_manuscript_lift r h).exists.choose)).comp finiteCover

theorem finiteMag_pull (r : Deck→*Joint) (h : fullFaces r) (g : Deck) :
    finiteMag r h (proj g)=magneticPart (manuscriptLift r h) (tripleU g) := by
  let f := (finite_manuscript_lift r h).exists.choose
  have e := DFunLike.congr_fun (finite_manuscript_lift r h).exists.choose_spec (tripleU g)
  change f (proj (tripleU g))=manuscriptLift r h (tripleU g) at e
  apply Subtype.ext
  change (↑(f (finiteCover (proj g))).1:M)=_
  rw [←cover_proj,e];rfl

def finiteLog (m : Residue→*U) (i : Fin 3) (a : Residue) := principalTurn ((m a:M) i i)

def defect (m : Residue→*U) (i : Fin 3) (a b : Residue) :=
  finiteLog m i a+finiteLog m i b-finiteLog m i (a*b)

def firstChern (m : Residue→*U) (i : Fin 3) (a b : Residue) : ℤ := ⌊defect m i a b⌋

theorem integral_defect (m : Residue→*U)
    (u : asMatrix (m.comp BundleCanonical.project) forwardU=uSign)
    (v : asMatrix (m.comp BundleCanonical.project) vAxis=vSign)
    (i : Fin 3) (a b : Residue) : defect m i a b=(firstChern m i a b:ℝ) := by
  let d:=m.comp BundleCanonical.project
  choose z h using principal_lifts d u v
  have logat (g : Deck) : finiteLog m i (proj g)=logarithm d i g := rfl
  let g:=rep a
  let k:=rep b
  have ea : proj g=a:=proj_rep _
  have eb : proj k=b:=proj_rep _
  have eq : defect m i a b=(bock (lines 1 i) g k+z i g+z i k-z i (g*k):ℤ) := by
    unfold defect
    rw [←ea,←eb,←proj_mul,logat,logat,logat,h,h,h]
    push_cast
    linear_combination lift_delta (lines 1 i) (phases d i) g k
  unfold firstChern;rw [eq,Int.floor_intCast]

theorem c1_is_closed (m : Residue→*U)
    (hu : asMatrix (m.comp BundleCanonical.project) forwardU=uSign)
    (hv : asMatrix (m.comp BundleCanonical.project) vAxis=vSign) (i : Fin 3) (a b c : Residue) :
    let Z:=firstChern m i

    Z b c-Z (a*b) c+Z a (b*c)-Z a b=0 := by
  dsimp only
  apply Int.cast_injective (α:=ℝ)
  push_cast
  simp_rw [←integral_defect m hu hv]
  simp only [defect,mul_assoc];ring

/-- The ordinary Whitney sum c2(L₀ ⊕ L₁ ⊕ L₂) on the finite group. -/
def whitney (m : Residue→*U) (a b c d : Residue) : ℤ :=
  firstChern m 0 a b * firstChern m 1 c d+
  firstChern m 0 a b * firstChern m 2 c d+
  firstChern m 1 a b * firstChern m 2 c d

def whitneyLog (m : Residue→*U) (a b c : Residue) :=
  finiteLog m 0 a*defect m 1 b c+finiteLog m 0 a*defect m 2 b c+finiteLog m 1 a*defect m 2 b c

theorem whitney_defect (m : Residue→*U)
    (u : asMatrix (m.comp BundleCanonical.project) forwardU=uSign)
    (v : asMatrix (m.comp BundleCanonical.project) vAxis=vSign) (a b c d : Residue) :
    δ₃ (whitneyLog m) a b c d=(whitney m a b c d:ℝ) := by
  unfold whitney
  push_cast
  simp_rw [←integral_defect m u v]
  simp only [δ₃,whitneyLog,defect,mul_assoc];ring

theorem whitney_pull (m : Residue→*U) (a b c : Deck) :
    (↑(whitneyLog m (proj a) (proj b) (proj c)):Turns)=magneticCharacter (m.comp BundleCanonical.project) a b c := by
  unfold whitneyLog defect magneticCharacter form pair cob1
  rw [←proj_mul]
  change (↑(_:ℝ):Turns)=↑(_ : ℝ)
  congr 1
  have eq (i : Fin 3) (g : Deck) : logarithm (m.comp BundleCanonical.project) i g=finiteLog m i (proj g) := rfl
  simp only [eq];ring

theorem finiteMag_axes (r : Deck→*Joint) (h : fullFaces r) :
    let m := (finiteMag r h).comp BundleCanonical.project
    asMatrix m forwardU=uSign ∧ asMatrix m vAxis=vSign := by
  dsimp only
  obtain ⟨_,lu,lv,_⟩:=lift_faces r h
  have t : tripleU forwardU=forwardU^3 := by decide +kernel
  constructor
  · change (↑(finiteMag r h (proj forwardU)):M)=uSign
    rw [finiteMag_pull,t,map_pow]
    change (↑((manuscriptLift r h forwardU)^3).1:M)=uSign
    rw [lu]
    change uSign^3=uSign
    rw [uSign,Matrix.diagonal_pow];congr 1;funext i;fin_cases i <;> norm_num
  · change (↑(finiteMag r h (proj vAxis)):M)=vSign
    rw [finiteMag_pull];change (↑(manuscriptLift r h vAxis).1:M)=vSign
    rw [lv];rfl

end OM5.BundleGlide
