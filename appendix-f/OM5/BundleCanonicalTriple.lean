module
public import OM5.BundleCanonicalMagnetic

/-! Algebraic side of Borel--Friedman--Morgan, Definition 11.1.3
and Proposition 11.3.6. This calculates the pairing of a lifted
commutator logarithm with the third holonomy logarithm for the wall.
It proves independence under both coroot-lattice changes directly.
The identification of this algebraic formula with the compact-group
Chern--Simons character is the cited Lie-group theorem. -/
@[expose] public noncomputable section
namespace OM5.BundleCanonical.Triple
open WallColour BundleLevel BundleMapping
open Lattice (coords inE8)

/-- Twice the joint commutator logarithm (Q₁+Q₂+Q₃). -/
def comm : Coord := ![0,0,0,-2,2,0,0,0]

/-- Twelve times the σ logarithm. Optional magnetic half-coroot
implements diag(-1,-1,1) in factor zero. -/
def znum (magnetic : Bool) (j : Fin 8) :=
  2*centerNumerator 1 j+(if magnetic then 3*simpleA 0 j else 0)
def zlog (magnetic : Bool) : Lattice.V := fun i=>(znum magnetic i:ℝ)/12

theorem lift_labels : (∀j,3*comm j=centerNumerator 1 j+centerNumerator 2 j+centerNumerator 3 j) ∧
    comm∈roots ∧ BundleHolonomy.du*BundleHolonomy.sv*BundleHolonomy.du⁻¹*BundleHolonomy.sv⁻¹=
      BundleHolonomy.diagonalZ := by
  refine ⟨by decide,by decide,?_⟩
  funext i
  change BundleHolonomy.D*BundleHolonomy.S*BundleHolonomy.D⁻¹*BundleHolonomy.S⁻¹=BundleHolonomy.Z
  rw [BundleHolonomy.DS];simp [mul_assoc]

def centralRoots (m : Bool) := {r : Coord | r∈roots ∧ 24∣BundleLevel.dot r (znum m)}
def centralizerLattice (m : Bool) := AddSubgroup.closure (centralRoots m)

set_option maxRecDepth 15000 in
theorem central_root_counts :
    (roots.filter (fun r=>decide (24∣BundleLevel.dot r (znum false)))).length=78 ∧
    (roots.filter (fun r=>decide (24∣BundleLevel.dot r (znum true)))).length=38 := by decide +kernel

private theorem central_tests (m : Bool) (r : Coord) (h : r∈centralizerLattice m) :
    inE8 r ∧ 24∣BundleLevel.dot r (znum m) := by
  induction h using AddSubgroup.closure_induction with
  | mem a ha => exact ⟨Lattice.roots_integral _ ha.1,ha.2⟩
  | zero => exact ⟨Lattice.cocharacters.zero_mem,by simp [BundleLevel.dot]⟩
  | add a b _ _ h k =>
      refine ⟨Lattice.cocharacters.add_mem h.1 k.1,?_⟩
      simpa [BundleLevel.dot,add_mul,Finset.sum_add_distrib] using dvd_add h.2 k.2
  | neg a _ h => exact ⟨Lattice.cocharacters.neg_mem h.1,by simpa [BundleLevel.dot] using h.2⟩

private theorem central_basis (m : Bool) (i : Fin 3) :
    simpleA i.succ∈centralizerLattice m ∧ simpleB i.succ∈centralizerLattice m := by
  have all : ∀b : Bool,∀k:Fin 3,simpleA k.succ∈centralRoots b ∧ simpleB k.succ∈centralRoots b := by
    unfold centralRoots;change ∀_ _,(_∈_ ∧ _∣_) ∧ (_∈_ ∧ _∣_);decide +kernel
  exact ⟨AddSubgroup.subset_closure (all m i).1,AddSubgroup.subset_closure (all m i).2⟩

/-- The lifted commutator has order precisely three modulo the
centralizer coroot lattice for both choices of magnetic holonomy. -/
theorem comm_order (m : Bool) (n : ℤ) : n • comm∈centralizerLattice m ↔ 3∣n := by
  have three : (3:ℤ) • comm∈centralizerLattice m := by
    let L:=centralizerLattice m
    have term (i : Fin 3) : centerNumerator i.succ∈L := by
      obtain ⟨h,k⟩:=central_basis m i
      have eq : centerNumerator i.succ=simpleA i.succ+(2:ℤ) • simpleB i.succ := by funext j;rfl
      rw [eq];exact L.add_mem h (L.zsmul_mem k 2)
    have e : (3:ℤ) • comm=centerNumerator 1+centerNumerator 2+centerNumerator 3 := by
      funext i;exact lift_labels.1 i
    rw [e];exact L.add_mem (L.add_mem (term 0) (term 1)) (term 2)
  constructor
  · intro h
    have v:=(central_tests m _ h).2
    have d : BundleLevel.dot (n • comm) (znum m)=n*16 := by
      have s : BundleLevel.dot comm (znum m)=16 := by cases m <;> decide
      unfold BundleLevel.dot at *;simp [Pi.smul_apply,zsmul_eq_mul,mul_assoc,←Finset.mul_sum,s]
    rw [d] at v;omega
  · rintro ⟨k,rfl⟩
    rw [mul_comm,mul_smul];exact (centralizerLattice m).zsmul_mem three k

private theorem real_int_pair (r s : Coord) (hr : inE8 r) (hs : inE8 s) :
    ∃n:ℤ,Lattice.dot (coords r) (coords s)=(n:ℝ) := by
  obtain ⟨n,h⟩:=Lattice.bilinear_div r s hr hs
  have d : (∑i,(r i:ℝ)*(s i:ℝ))=4*(n:ℝ) := by exact_mod_cast h
  refine ⟨n,?_⟩;unfold Lattice.dot coords
  simp_rw [show ∀a b:ℝ,(a/2)*(b/2)=(a*b)/4 by intros;ring]
  rw [←Finset.sum_div,d];ring

private theorem paired (m : Bool) (r : Coord) :
    Lattice.dot (coords r) (zlog m)=(BundleLevel.dot r (znum m):ℝ)/24 := by
  simp only [Lattice.dot,coords,zlog,BundleLevel.dot,Int.cast_sum,Int.cast_mul,Finset.sum_div]
  apply Finset.sum_congr rfl;intro i _;ring

theorem generic_pair (m : Bool) : Lattice.dot (coords comm) (zlog m)=2/3 := by
  rw [paired,show BundleLevel.dot comm (znum m)=16 by cases m <;> decide];norm_num

/-- Actual invariant on the two logarithm cosets. The third logarithm
may be shifted by any E8 cocharacter and the lifted commutator logarithm
by any sum of coroots centralizing the third holonomy. -/
theorem independent_pair (m : Bool) (b a : Coord) (hb : b∈centralizerLattice m) (ha : inE8 a) :
    (↑(Lattice.dot (coords comm+coords b) (zlog m+coords a)):Turns)=↑(-(1/3:ℝ)) := by
  have ⟨bi,bv⟩:=(central_tests m b hb).2
  have h : Lattice.dot (coords b) (zlog m)=(bi:ℝ) := by rw [paired,bv];push_cast;ring
  obtain ⟨ca,ce⟩:=real_int_pair comm a (Lattice.roots_integral _ lift_labels.2.1) ha
  obtain ⟨ba,be⟩:=real_int_pair b a (central_tests m _ hb).1 ha
  have add (x y z t : Lattice.V) : Lattice.dot (x+y) (z+t)=
    Lattice.dot x z+Lattice.dot x t+Lattice.dot y z+Lattice.dot y t := by
    simp [Lattice.dot,add_mul,mul_add,Finset.sum_add_distrib];ring
  rw [add,generic_pair,h,ce,be]
  have e : (2/3+(ca:ℝ)+bi+ba:ℝ)= -(1/3:ℝ)+((1+ca+bi+ba:ℤ):ℝ) := by push_cast;ring
  rw [e,AddCircle.coe_add];simp

end OM5.BundleCanonical.Triple
