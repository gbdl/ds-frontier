module
public import OM5.BundleGlideIndependence

/-! The magnetic cup product using principal arguments of entries of an
arbitrary compatible unitary representation. No logarithms for the
half-glide and no choice of lift are inputs. -/
@[expose] public noncomputable section
namespace OM5.BundleGlide
open BundleMapping BundleHolonomy Matrix
open BundleDeterminantLift (circle circle_add circle_int)

def logarithm (r : Deck→*U) (i : Fin 3) (g : Deck) := principalTurn (asMatrix r g i i)

def pair (r : Deck→*U) (i j : Fin 3) (g h k : Deck) :=
  logarithm r i g * cob1 (logarithm r j) h k

def form (r : Deck→*U) (g h k : Deck) : ℝ :=
  pair r 0 1 g h k + pair r 0 2 g h k + pair r 1 2 g h k

def magneticCharacter (r : Deck→*U) (g h k : Deck) : Turns := ↑(form r g h k)

private theorem circle_equal {a b : ℝ} (h : circle a=circle b) : ∃n:ℤ,a=b+n := by
  have f (x : ℝ) : phase (3*x)=circle x := by
    unfold phase circle;congr 2;push_cast;ring
  rw [←f,←f] at h
  obtain ⟨n,hn⟩ := (phase_lattice _ _).mp h
  exact ⟨n,by linarith⟩

theorem principal_lifts (r : Deck→*U) (u : asMatrix r forwardU=uSign) (v : asMatrix r vAxis=vSign) :
    ∀i g,∃n:ℤ,logarithm r i g=lift (lines 1 i) (phases r i) g+n := by
  intro i g
  have diag := congrFun (congrFun (DFunLike.congr_fun (magnetic_classification r u v) g) i) i
  change asMatrix r g i i=(diagonal (fun k=>circle (lift (lines 1 k) (phases r k) g))) i i at diag
  rw [diagonal_apply_eq] at diag
  apply circle_equal
  unfold logarithm
  rw [diag]
  apply circle_principal
  exact Complex.norm_exp_ofReal_mul_I _

private theorem chain_sum (A B : Deck→Deck→Deck→ℝ) :
    chain (fun g h k=>A g h k+B g h k)=chain A+chain B := by unfold chain;ring

/-- This computes the principal-logarithm Chern representative obtained
from every matrix word of r, rather than an independently specified
model split character. -/
theorem magnetic_period (r : Deck→*U) (u : asMatrix r forwardU=uSign) (v : asMatrix r vAxis=vSign) :
    chain (magneticCharacter r)=↑(1/2:ℝ) := by
  choose p hp using principal_lifts r u v
  have b (j : Fin 3) (h k : Deck) :
      cob1 (logarithm r j) h k=↑(bock (lines 1 j) h k+cob1 (p j) h k:ℤ) := by
    unfold cob1
    simp_rw [hp]
    push_cast
    linear_combination lift_delta (lines 1 j) (phases r j) h k
  have eq (i j : Fin 3) : pair r i j = fun g h k=>
      (lift (lines 1 i) (phases r i) g+p i g)*(bock (lines 1 j) h k+cob1 (p j) h k:ℤ) := by
    funext g h k;rw [pair,hp,b]
  have e : chain (form r)=liftedC2 1 (phases r) p := by
    unfold form liftedC2
    rw [chain_sum,chain_sum,eq,eq,eq]
  have turn : chain (magneticCharacter r)=((chain (form r):ℝ):Turns) := by simp [magneticCharacter,chain]
  rw [turn,e]
  obtain ⟨n,en⟩:=independent_c2 1 (phases r) p
  rw [en]
  simp

/-- Once the global character is restricted by its natural sum law up
to a coboundary, the period follows for every compatible half-return
in both factors. Neither half-return appears among the data. -/
theorem independent_wall (C : Deck→Deck→Deck→Turns)
    (closed : ∀g h k l,cob3 C g h k l=0) (norm : normalized C)
    (r : Deck→*U) (u : asMatrix r forwardU=uSign) (v : asMatrix r vAxis=vSign)
    (e : Deck→*H) (frame : H) (ef : e forwardU=frame*mapH du*frame⁻¹)
    (F : H→H→H→Turns) (fnorm : normalized F) (D : Deck→Deck→Turns)
    (restrictC : ∀g h k,C (tripleU g) (tripleU h) (tripleU k)=
      magneticCharacter r g h k+F (e (tripleU g)) (e (tripleU h)) (e (tripleU k))+d2 D g h k) :
    chain C=↑(1/2:ℝ)-torusCycle C := by
  have cube : e forwardU ^ 3=1 := by rw [ef,conj_pow,generic_clock_cube,mul_one,mul_inv_cancel]
  have expand : chain (fun g h k=>C (tripleU g) (tripleU h) (tripleU k))=
      chain (magneticCharacter r)+chain (fun g h k=>F (e (tripleU g)) (e (tripleU h)) (e (tripleU k)))+chain (d2 D) := by
    unfold chain;simp_rw [restrictC];abel
  rw [klein_period e cube F fnorm.1 fnorm.2.1 fnorm.2.2,cycle,add_zero,add_zero,magnetic_period r u v,
    triple_degree C closed norm] at expand
  rw [←expand,double_degree C closed norm];abel

end OM5.BundleGlide
