module
public import OM5.BundleGlideFullTurn

/-! The three full-circle matrices given in the manuscript, and the
consequences for every compatible extension in the explicit central
quotient. No A or B half-glide matrix is an input to these statements. -/
@[expose] public noncomputable section
namespace OM5.BundleGlide
open BundleMapping BundleHolonomy Matrix PhysicalWall

def uMatrix : SU := ⟨uSign,diagonal_unit _ _ _ (by norm_num) (by norm_num) (by norm_num) (by norm_num)⟩
def vMatrix : SU := ⟨vSign,diagonal_unit _ _ _ (by norm_num) (by norm_num) (by norm_num) (by norm_num)⟩
def clockInFrame : H := mapH constantFrame*mapH du*(mapH constantFrame)⁻¹
def uLift : Lift := (uMatrix,clockInFrame)
def vLift : Lift := (vMatrix,mapH sv)
def fullLift : Lift := (vMatrix,mapH wz)
/-- Literal magnetic u return and the common electric clock before
the central reallocation. -/
def manuscriptU : Lift := (Z*uMatrix,mapH du)

theorem magnetic_full_faces :
    (manuscriptU.1:M)=magneticU ∧ (vLift.1:M)=diagonal (kv true) ∧
      (fullLift.1:M)=diagonal (kv true) ∧ magneticU^3=uSign := by
  refine ⟨?_,rfl,rfl,magnetic_u_cubed⟩
  change (Z:M)*uSign=magneticU
  rw [Z_scalar,smul_mul,one_mul,magnetic_u_uncubed];rfl

theorem same_u_face : project manuscriptU=project uLift := by
  have words : electricCentre*suWords forwardU=du := by
    funext i;apply Subtype.ext
    change (electricCentre i:M)*blockWords forwardU i=(D:M)
    rw [show blockWords forwardU=_ from blocks_generators.1]
    have rr:=zeta_root.pow_eq_one
    have aa : zeta*zeta^2=1 := by linear_combination rr
    fin_cases i <;> simp [electricCentre,D,Z_scalar,smul_pow,smul_smul,aa,mul_comm (zeta^2) zeta]
  have raw : jointCentre*uLift=manuscriptU := by
    refine Prod.ext ?_ ?_
    · rfl
    change mapH electricCentre*clockInFrame=mapH du
    have e : wallRepresentation forwardU=clockInFrame := generic_quotient_frame.1
    rw [←e];change (QuotientGroup.mk' centralSubgroup electricCentre)*(QuotientGroup.mk' centralSubgroup (suWords forwardU))=_
    rw [←map_mul,words];rfl
  rw [←raw,map_mul,show project jointCentre=1 from (QuotientGroup.eq_one_iff _).mpr (Subgroup.mem_zpowers _),one_mul]

def fullFaces (r : Deck→*Joint) : Prop :=
  r forwardU=project manuscriptU ∧ r vAxis=project vLift ∧ r (torusDeck 0 0 1)=project fullLift

/-- The unadjusted geometric Wilson lines fix a unique product lift
of an arbitrarily given full joint-quotient representation. -/
theorem manuscript_lift (r : Deck→*Joint) (h : fullFaces r) :
    ∃!l : Deck→*Lift, project.comp l=r ∧ l forwardU=uLift ∧ l vAxis=vLift ∧ l (torusDeck 0 0 1)=fullLift :=
  lift_full_faces r _ _ _ (h.1.trans same_u_face) h.2.1 h.2.2 rfl rfl

def electricPart (l : Deck→*Lift) : Deck→*H := (MonoidHom.snd _ _).comp l
def magneticPart (l : Deck→*Lift) : Deck→*U := ((specialUnitaryGroup (Fin 3) ℂ).inclusion
    (fun _ h=>(mem_specialUnitaryGroup_iff.mp h).1)).comp ((MonoidHom.fst _ _).comp l)

/-- The two canonical factors on the threefold cover, constructed by
choosing the unique simultaneous product lift of the three full faces. -/
def manuscriptLift (r : Deck→*Joint) (h : fullFaces r) := (manuscript_lift r h).exists.choose

theorem lift_faces (r : Deck→*Joint) (h : fullFaces r) :
    project.comp (manuscriptLift r h)=r ∧ manuscriptLift r h forwardU=uLift ∧
      manuscriptLift r h vAxis=vLift ∧ manuscriptLift r h (torusDeck 0 0 1)=fullLift :=
  (manuscript_lift r h).exists.choose_spec

theorem cover_factors (r : Deck→*Joint) (h : fullFaces r) :
    let l := manuscriptLift r h
    chain (magneticCharacter ((magneticPart l).comp tripleU))=↑(1/2:ℝ) ∧
    ∀g, electricPart l (tripleU g)=electricPart l (kleinProjection g) := by
  intro l
  obtain ⟨_,u,v,_⟩:=lift_faces r h
  change l forwardU=uLift at u
  change l vAxis=vLift at v
  have three : tripleU forwardU=forwardU^3 := by decide +kernel
  have m : (uLift.1:M)^3=uSign := by
    change uSign^3=uSign
    rw [uSign,diagonal_pow];congr 1;funext i;fin_cases i <;> norm_num
  constructor
  · apply magnetic_period
    · change (↑(l (tripleU forwardU)).1:M)=uSign
      rw [three,map_pow,u];exact m
    · change (↑(l vAxis).1:M)=vSign
      rw [v];rfl
  · apply electric_klein (electricPart l) (mapH constantFrame)
    change (l forwardU).2=clockInFrame
    rw [u];rfl

/-- For the universal character comparison, only functoriality on this
genuine product lift (up to a coboundary) remains. The factor
representations and all three input Wilson matrices are determined. -/
theorem physical_branch (r : Deck→*Joint) (h : fullFaces r)
    (C : Deck→Deck→Deck→Turns) (closed : ∀g h k l,cob3 C g h k l=0) (norm : normalized C)
    (F : H→H→H→Turns) (fnorm : normalized F) (D : Deck→Deck→Turns)
    (restrictC : ∀g k j,
      let l := manuscriptLift r h
      C (tripleU g) (tripleU k) (tripleU j)=magneticCharacter ((magneticPart l).comp tripleU) g k j+
        F (electricPart l (tripleU g)) (electricPart l (tripleU k)) (electricPart l (tripleU j))+d2 D g k j)
    (generic : torusCycle C=↑(-(1/3:ℝ))) : chain C=↑(-(1/6:ℝ)) := by
  let l:=manuscriptLift r h
  have measured:=cover_factors r h
  have e : chain (fun g k j=>F (electricPart l (tripleU g)) (electricPart l (tripleU k)) (electricPart l (tripleU j)))=0 := by
    have xx : electricPart l (tripleU x)=1 := by
      rw [measured.2,show kleinProjection x=1 from rfl,map_one]
    simp [chain,xx,fnorm.1,fnorm.2.1,fnorm.2.2]
  have expand : chain (fun g h k=>C (tripleU g) (tripleU h) (tripleU k))=
      chain (magneticCharacter ((magneticPart l).comp tripleU))+
        chain (fun g h k=>F (electricPart l (tripleU g)) (electricPart l (tripleU h)) (electricPart l (tripleU k)))+chain (d2 D) := by
    unfold chain;simp_rw [restrictC];dsimp only [l];abel
  rw [e,BundleMapping.cycle,add_zero,add_zero,measured.1,triple_degree C closed norm] at expand
  apply (branches generic).2.mp
  rw [←expand,double_degree C closed norm];abel

end OM5.BundleGlide
