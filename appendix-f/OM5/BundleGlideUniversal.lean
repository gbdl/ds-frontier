module
public import OM5.BundleGlideExtensions

/-! The restriction test for a single class on the joint structure
group. It is imposed once on diagonal magnetic matrices times H, with
no references in the test to the compactification or a deck word.
All representations with the manuscript's full-circle faces then give
the same two periods. -/
@[expose] public noncomputable section
namespace OM5.BundleGlide
open BundleMapping BundleHolonomy Matrix

def diagonalMag (a : Lift) : Prop := (a.1:M)=diagonal (fun j=>(a.1:M) j j)
def entry (a : Lift) (i : Fin 3) := principalTurn ((a.1:M) i i)

def universalPair (i j : Fin 3) (a b c : Lift) :=
  entry a i * (entry c j-entry (b*c) j+entry b j)

def toralChern (a b c : Lift) : Turns :=
  ↑(universalPair 0 1 a b c+universalPair 0 2 a b c+universalPair 1 2 a b c)

def groupBoundary {G : Type*} [Group G] (P : G→G→Turns) (a b c : G) :=
  P b c-P (a*b) c+P a (b*c)-P a b

/-- Restriction of a putative universal flat character to T_m × H.
The first summand is evaluated from the diagonal matrices; F is the
electric factor. P permits any change of the cochain representative. -/
def toralRestriction (K : Joint→Joint→Joint→Turns) (F : H→H→H→Turns)
    (P : Lift→Lift→Turns) : Prop :=
  ∀ a b c,diagonalMag a→diagonalMag b→diagonalMag c→
    K (project a) (project b) (project c)=toralChern a b c+F a.2 b.2 c.2+groupBoundary P a b c

def pull (K : Joint→Joint→Joint→Turns) (r : Deck→*Joint) (a b c : Deck) :=
  K (r a) (r b) (r c)

def referenceValue (K : Joint→Joint→Joint→Turns) :=
  let u:=project manuscriptU
  let v:=project vLift
  let s:=project fullLift
  K u v s-K u s v-K v u s+K v s u+K s u v-K s v u

theorem generic_reference (K : Joint→Joint→Joint→Turns) (r : Deck→*Joint) (h : fullFaces r) :
    torusCycle (pull K r)=referenceValue K := by
  unfold torusCycle pull referenceValue
  rw [show torusDeck 1 0 0=forwardU from rfl,show torusDeck 0 1 0=vAxis from rfl,h.1,h.2.1,h.2.2]

private theorem magnetic_diagonal (r : Deck→*Joint) (h : fullFaces r) (g : Deck) :
    diagonalMag (manuscriptLift r h g) := by
  let m:=magneticPart (manuscriptLift r h)
  obtain ⟨_,u,v,_⟩:=lift_faces r h
  have au : asMatrix m forwardU=uSign := by
    change (↑((manuscriptLift r h) forwardU).1:M)=uSign;rw [u];rfl
  have bv : asMatrix m vAxis=vSign := by
    change (↑((manuscriptLift r h) vAxis).1:M)=vSign;rw [v];rfl
  change (asMatrix m g)=diagonal (fun j=>asMatrix m g j j)
  rw [magnetic_classification m au bv]
  change diagonal _=diagonal (fun j=>diagonal _ j j)
  simp only [diagonal_apply_eq]

/-- Two measured values for every compatible joint representation.
Only a single global class and its restriction on the product subgroup
enter, with no per-wall comparison, glide matrix or phase supplied. -/
theorem universal_glide_periods (K : Joint→Joint→Joint→Turns)
    (closed : ∀a b c d,K b c d-K (a*b) c d+K a (b*c) d-K a b (c*d)+K a b c=0)
    (norm : normalized K) (F : H→H→H→Turns) (fnorm : normalized F) (P : Lift→Lift→Turns)
    (relation : toralRestriction K F P) (r : Deck→*Joint) (h : fullFaces r) :
    torusCycle (pull K r)=referenceValue K ∧ chain (pull K r)=↑(1/2:ℝ)-referenceValue K := by
  let l:=manuscriptLift r h
  let a:=l.comp tripleU
  have proj (g : Deck) : project (l g)=r g := DFunLike.congr_fun (lift_faces r h).1 g
  have dc : ∀g h k j,cob3 (pull K r) g h k j=0 := by
    intros;unfold cob3 pull;simp only [map_mul];apply closed
  have nm : normalized (pull K r) := ⟨fun _ _=>by simp [pull,norm.1],
    fun _ _=>by simp [pull,norm.2.1],fun _ _=>by simp [pull,norm.2.2]⟩
  have factor (g k j : Deck) :
      pull K r (tripleU g) (tripleU k) (tripleU j)=magneticCharacter ((magneticPart l).comp tripleU) g k j+
        F (electricPart l (tripleU g)) (electricPart l (tripleU k)) (electricPart l (tripleU j))+
        d2 (fun x y=>P (a x) (a y)) g k j := by
    unfold pull;rw [←proj,←proj,←proj]
    rw [relation _ _ _ (magnetic_diagonal ..) (magnetic_diagonal ..) (magnetic_diagonal ..)]
    unfold groupBoundary d2 magneticCharacter form pair cob1 toralChern universalPair
    have logs (i : Fin 3) (q : Deck) : logarithm ((magneticPart l).comp tripleU) i q=entry (a q) i := rfl
    simp only [logs,map_mul]
    rfl
  have measured:=cover_factors r h
  have electric : chain (fun g k j=>F (electricPart l (tripleU g)) (electricPart l (tripleU k)) (electricPart l (tripleU j)))=0 := by
    have xx : electricPart l (tripleU x)=1 := by rw [measured.2,show kleinProjection x=1 from rfl,map_one]
    simp [chain,xx,fnorm.1,fnorm.2.1,fnorm.2.2]
  have ex : chain (fun g k j=>pull K r (tripleU g) (tripleU k) (tripleU j))=
      chain (magneticCharacter ((magneticPart l).comp tripleU))+
      chain (fun g k j=>F (electricPart l (tripleU g)) (electricPart l (tripleU k)) (electricPart l (tripleU j)))+
      chain (d2 (fun x y=>P (a x) (a y))) := by unfold chain;simp_rw [factor];abel
  rw [electric,cycle,add_zero,add_zero,measured.1,triple_degree _ dc nm] at ex
  refine ⟨generic_reference K r h,?_⟩
  rw [←generic_reference K r h,←ex,double_degree _ dc nm];abel

end OM5.BundleGlide
