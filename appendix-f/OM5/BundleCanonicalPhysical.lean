module
public import OM5.BundleCanonicalRestriction
public import OM5.BundleCanonicalRootSpan
public import OM5.BundleGlideCharacteristicRestriction

/-! The Borel--Friedman--Morgan torus comparison and ordinary product
and Whitney restrictions together suffice for the full two-cycle
statement, for every allowed lift of the glides. No four-dimensional
differential-character comparison or numerical phase is an input. -/
@[expose] public noncomputable section
namespace OM5.BundleCanonical
open BundleMapping BundleHolonomy BundleGlide
set_option backward.isDefEq.respectTransparency false

private theorem pull_closed {A G : Type*} [Group A] [Group G] (f : A→*G)
    (K : Level G) (h : closing K) : closing (restrict4 f K) := by
  intro a b c d e
  simpa only [restrict4,δ₄,map_mul] using h (f a) (f b) (f c) (f d) (f e)

private theorem pull_norm {G : Type*} [Group G] (f : Residue→*G)
    (K : Level G) (h : normalize4 K) : normalizedLevel (restrict4 f K) := by
  refine ⟨?_,?_,?_⟩ <;> intros <;> simp only [restrict4,map_one] <;>
    first | apply h.1 | apply h.2.1 | apply h.2.2

/-- The first two assumptions about the level are ordinary restriction
laws on groups, with arbitrary integral cochain corrections. The final
comparison is the geometric three-torus theorem for the two holonomy
logarithms; even their representatives can be chosen freely. -/
theorem compatible_wall (r : Deck→*Joint) (h : fullFaces r) (K : Level Joint) (C : Level SU) (E : Level H)
    (kc : closing K) (kn : normalize4 K) (ec : closing E) (en : normalize4 E)
    (negative : Bool) (P : Correction Lift) (W : Correction SU)
    (product : productClass K C E negative P) (whitney : whitneyClass C W)
    (b a : WallColour.Coord) (hb : b∈Triple.centralizerLattice true) (ha : Lattice.inE8 a)
    (torusFormula : torusCycle (finitePhase (restrictedJoint r h K))=
      (↑(Lattice.dot (Lattice.coords Triple.comm+Lattice.coords b)
        (Triple.zlog true+Lattice.coords a)):Turns)) :
    torusCycle (finitePhase (restrictedJoint r h K))=↑(-(1/3:ℝ)) ∧
    chain (finitePhase (restrictedJoint r h K))=↑(-(1/6:ℝ)) := by
  have generic := torusFormula.trans (Triple.independent_pair true b a hb ha)
  obtain ⟨j,law⟩:=pull_is_integral_restriction r h K C E negative P W product whitney
  have cover := integral_cover_periods r h _ _ (pull_closed _ _ kc) (pull_norm _ _ kn)
    (pull_closed _ _ ec) (pull_norm _ _ en) negative j law
  exact ⟨generic,(branches generic).2.mp cover.2⟩

end OM5.BundleCanonical
