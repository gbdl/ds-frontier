module
public import OM5.BundleMappingCharacters
public import OM5.BundleMappingHolonomy

/-! Finite covering transfer on the explicit fundamental cycle. The prism
homotopy below compares lifts sheet by sheet and only uses the bar cocycle
equation. It applies in particular with coefficients ℝ/ℤ. -/
@[expose] public noncomputable section
namespace OM5.BundleMapping

structure Sheets (I : Type*) where
  move : Deck→I ≃ I
  law : ∀g h i,move (g*h) i=move h (move g i)
  rep : I→Deck

variable {I A : Type*} [AddCommGroup A]
namespace Sheets
variable (B : Sheets I)

def edge (i : I) (g : Deck) := B.rep i*g*(B.rep (B.move g i))⁻¹

theorem transport (i : I) (g : Deck) : B.edge i g*B.rep (B.move g i)=B.rep i*g := by simp [edge,mul_assoc]

theorem edges (i : I) (g h : Deck) : B.edge i (g*h)=B.edge i g*B.edge (B.move g i) h := by
  simp [edge,B.law,mul_assoc]

def upstairs (C : Deck→Deck→Deck→A) (i : I) (g h k : Deck) :=
  C (B.edge i g) (B.edge (B.move g i) h) (B.edge (B.move h (B.move g i)) k)

def prismTerm (C : Deck→Deck→Deck→A) (i : I) (g h : Deck) :=
  C (B.rep i) g h-C (B.edge i g) (B.rep (B.move g i)) h+
    C (B.edge i g) (B.edge (B.move g i) h) (B.rep (B.move h (B.move g i)))

theorem homotopy (C : Deck→Deck→Deck→A) (closed : ∀g h k l,cob3 C g h k l=0) (i : I) (g h k : Deck) :
    C g h k-B.upstairs C i g h k=
    B.prismTerm C (B.move g i) h k-B.prismTerm C i (g*h) k+B.prismTerm C i g (h*k)-B.prismTerm C i g h := by
  let j := B.move g i
  let l := B.move h j
  let m := B.move k l
  let G := B.edge i g
  let H := B.edge j h
  let K := B.edge l k
  let tot := cob3 C (B.rep i) g h k-cob3 C G (B.rep j) h k+cob3 C G H (B.rep l) k-cob3 C G H K (B.rep m)
  have zero : tot=0 := by simp [tot,closed]
  have id : C g h k-B.upstairs C i g h k-
      (B.prismTerm C (B.move g i) h k-B.prismTerm C i (g*h) k+B.prismTerm C i g (h*k)-B.prismTerm C i g h)=tot := by
    dsimp only [upstairs,prismTerm,cob3,tot,j,l,m,G,H,K]
    simp only [B.law,B.edges,B.transport]
    abel
  exact sub_eq_zero.mp (id.trans zero)

theorem transfer [Fintype I] (C : Deck→Deck→Deck→A) (closed : ∀g h k l,cob3 C g h k l=0) :
    (∑i,chain (B.upstairs C i))=Fintype.card I • chain C := by
  let P (g h : Deck) := ∑i,B.prismTerm C i g h
  have point (g h k : Deck) :
      Fintype.card I • C g h k-(∑i,B.upstairs C i g h k)=d2 P g h k := by
    have z := Finset.sum_congr (s₁:=Finset.univ) rfl (fun i _=>B.homotopy C closed i g h k)
    simp only [Finset.sum_sub_distrib,Finset.sum_add_distrib,Finset.sum_const,Finset.card_univ] at z
    rw [(B.move g).sum_comp (fun i=>B.prismTerm C i h k)] at z
    exact z
  have cyc := cycle P
  simp_rw [←funext (fun g=>funext (fun h=>funext (fun k=>point g h k)))] at cyc
  unfold chain at *
  simp only [Finset.sum_neg_distrib,Finset.sum_sub_distrib,Finset.sum_add_distrib,smul_sub,smul_add,smul_neg]
  abel_nf at cyc ⊢
  exact sub_eq_zero.mp (by abel_nf;abel_nf at cyc;first | exact cyc | exact neg_eq_zero.mp (by rw [←cyc];abel))

end Sheets

def normalized {G : Type*} [One G] (C : G→G→G→A) :=
  (∀h k,C 1 h k=0) ∧ (∀g k,C g 1 k=0) ∧ (∀g h,C g h 1=0)

def tripleMove (g : Deck) : ZMod 3 ≃ ZMod 3 where
  toFun i := (sign g.s:ZMod 3)*(i+g.u)
  invFun j := (sign g.s:ZMod 3)*j-g.u
  left_inv i := by
    have s : (sign g.s:ZMod 3)*(sign g.s:ZMod 3)=1 := by rw [←Int.cast_mul,sign_sq,Int.cast_one]
    simp [←mul_assoc,s]
  right_inv j := by
    have s : (sign g.s:ZMod 3)*(sign g.s:ZMod 3)=1 := by rw [←Int.cast_mul,sign_sq,Int.cast_one]
    simp [←mul_assoc,s]

def threeSheets : Sheets (ZMod 3) where
  move := tripleMove
  law g h i := by
    change (sign (compose g h).s:ZMod 3)*(i+(compose g h).u)=_
    have s : (sign g.s:ZMod 3)*(sign g.s:ZMod 3)=1 := by rw [←Int.cast_mul,sign_sq,Int.cast_one]
    simp [compose,tripleMove,sign_add]
    linear_combination (h.u:ZMod 3)* (sign h.s:ZMod 3)*s
  rep i := ⟨if i=2 then -1 else i.val,0,0⟩

theorem lifted_three (C : Deck→Deck→Deck→A) (norm : normalized C) :
    (∑i,chain (threeSheets.upstairs C i))=chain (fun g h k=>C (tripleU g) (tripleU h) (tripleU k)) := by
  have ss (f : ZMod 3→A) : (∑i,f i)=f 0+f 1+f 2 := by
    rw [show (Finset.univ:Finset (ZMod 3))={0,1,2} by decide]
    simp [show (1:ZMod 3)≠2 by decide,show (0:ZMod 3)≠2 by decide];abel
  rw [ss]
  obtain ⟨n₁,n₂,n₃⟩:=norm
  change
    (- C 1 ⟨0,-1,0⟩ ⟨0,1,-1⟩ + C ⟨0,-1,0⟩ 1 ⟨0,1,-1⟩ - C 1 ⟨0,0,-1⟩ ⟨0,-1,0⟩ + C ⟨0,-1,0⟩ ⟨0,1,-1⟩ 1 - C ⟨0,0,-1⟩ 1 ⟨0,-1,0⟩ + C ⟨0,0,-1⟩ ⟨0,-1,0⟩ 1) +
    (- C 1 ⟨0,-1,0⟩ ⟨0,1,-1⟩ + C ⟨0,-1,0⟩ 1 ⟨0,1,-1⟩ - C 1 ⟨0,0,-1⟩ ⟨0,-1,0⟩ + C ⟨0,-1,0⟩ ⟨0,1,-1⟩ ⟨-3,0,0⟩ - C ⟨0,0,-1⟩ ⟨-3,0,0⟩ ⟨0,-1,0⟩ + C ⟨0,0,-1⟩ ⟨0,-1,0⟩ ⟨-3,0,0⟩) +
    (- C ⟨-3,0,0⟩ ⟨0,-1,0⟩ ⟨3,1,-1⟩ + C ⟨0,-1,0⟩ ⟨-3,0,0⟩ ⟨3,1,-1⟩ - C ⟨-3,0,0⟩ ⟨3,0,-1⟩ ⟨0,-1,0⟩ + C ⟨0,-1,0⟩ ⟨0,1,-1⟩ 1 - C ⟨0,0,-1⟩ 1 ⟨0,-1,0⟩ + C ⟨0,0,-1⟩ ⟨0,-1,0⟩ 1) =
    - C ⟨-3,0,0⟩ ⟨0,-1,0⟩ ⟨3,1,-1⟩ + C ⟨0,-1,0⟩ ⟨-3,0,0⟩ ⟨3,1,-1⟩ - C ⟨-3,0,0⟩ ⟨3,0,-1⟩ ⟨0,-1,0⟩ + C ⟨0,-1,0⟩ ⟨0,1,-1⟩ ⟨-3,0,0⟩ - C ⟨0,0,-1⟩ ⟨-3,0,0⟩ ⟨0,-1,0⟩ + C ⟨0,0,-1⟩ ⟨0,-1,0⟩ ⟨-3,0,0⟩
  simp only [n₁,n₂,n₃]
  abel

theorem triple_degree (C : Deck→Deck→Deck→A) (closed : ∀g h k l,cob3 C g h k l=0) (norm : normalized C) :
    chain (fun g h k=>C (tripleU g) (tripleU h) (tripleU k))=3 • chain C := by
  rw [←lifted_three C norm]
  simpa using threeSheets.transfer C closed

end OM5.BundleMapping
