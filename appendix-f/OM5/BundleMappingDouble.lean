module
public import OM5.BundleMappingTransfer

/-! Explicit double covering by the ordinary three-torus. A finite
four-chain identifies its transferred fundamental cycle with the six
staircase tetrahedra for its oriented unit cube. -/
@[expose] public noncomputable section
namespace OM5.BundleMapping

variable {A : Type*} [AddCommGroup A]

def twoSheets : Sheets (ZMod 2) where
  move g :=
    { toFun i := i+g.s
      invFun j := j-g.s
      left_inv i := by change i+↑g.s-↑g.s=i; simp
      right_inv i := by change i-↑g.s+↑g.s=i; simp }
  law g h i := by change i+↑(g.s+h.s)=(i+g.s)+h.s;push_cast;abel
  rep i := ⟨0,0,i.val⟩

/-- Commuting translations on the double cover, in a full turn of σ. -/
def torusDeck (u v n : ℤ) : Deck := ⟨u,v,2*n⟩

@[simp] theorem torus_mul (u v n a b c : ℤ) :
    torusDeck u v n*torusDeck a b c=torusDeck (u+a) (v+b) (n+c) := by
  change compose _ _=_;simp [compose,torusDeck,sign];ring

private theorem torus_zero : torusDeck 0 0 0=1 := rfl

def torusCycle (C : Deck→Deck→Deck→A) := C (torusDeck 1 0 0) (torusDeck 0 1 0) (torusDeck 0 0 1)
    - C (torusDeck 1 0 0) (torusDeck 0 0 1) (torusDeck 0 1 0)
    - C (torusDeck 0 1 0) (torusDeck 1 0 0) (torusDeck 0 0 1)
    + C (torusDeck 0 1 0) (torusDeck 0 0 1) (torusDeck 1 0 0)
    + C (torusDeck 0 0 1) (torusDeck 1 0 0) (torusDeck 0 1 0)
    - C (torusDeck 0 0 1) (torusDeck 0 1 0) (torusDeck 1 0 0)

private def filling (E : Deck→Deck→Deck→Deck→A) :=
    - E (torusDeck (-1) (-1) (-1)) (torusDeck 1 0 0) (torusDeck 0 1 0) (torusDeck 0 0 1)
    + E (torusDeck (-1) (-1) (-1)) (torusDeck 1 0 0) (torusDeck 0 0 1) (torusDeck 0 1 0)
    + E (torusDeck (-1) (-1) (-1)) (torusDeck 0 1 0) (torusDeck 1 0 0) (torusDeck 0 0 1)
    - E (torusDeck (-1) (-1) (-1)) (torusDeck 0 1 0) (torusDeck 0 0 1) (torusDeck 1 0 0)
    - E (torusDeck (-1) (-1) (-1)) (torusDeck 0 0 1) (torusDeck 1 0 0) (torusDeck 0 1 0)
    + E (torusDeck (-1) (-1) (-1)) (torusDeck 0 0 1) (torusDeck 0 1 0) (torusDeck 1 0 0)
    - E (torusDeck (-1) 0 0) (torusDeck 0 (-1) (-1)) (torusDeck 0 1 0) (torusDeck 0 0 1)
    + E (torusDeck (-1) 0 0) (torusDeck 0 (-1) (-1)) (torusDeck 0 0 1) (torusDeck 0 1 0)
    + E (torusDeck (-1) 0 0) (torusDeck 0 (-1) 0) (torusDeck 0 1 (-1)) (torusDeck 1 0 0)
    + E (torusDeck (-1) 0 0) (torusDeck 0 (-1) 0) (torusDeck 0 0 (-1)) (torusDeck 0 1 0)
    - E (torusDeck (-1) 0 0) (torusDeck 0 (-1) 0) (torusDeck 0 0 (-1)) (torusDeck 0 0 1)
    - E (torusDeck 1 0 0) (torusDeck 0 1 0) (torusDeck (-1) (-1) 0) (torusDeck 1 0 0)
    - E (torusDeck 1 0 0) (torusDeck 0 1 0) (torusDeck 0 (-1) 0) (torusDeck 0 1 0)
    - E (torusDeck 0 (-1) 0) (torusDeck (-1) 0 (-1)) (torusDeck 1 0 0) (torusDeck 0 1 0)
    + E (torusDeck 0 (-1) 0) (torusDeck (-1) 0 (-1)) (torusDeck 0 1 0) (torusDeck 1 0 0)
    + E (torusDeck 0 (-1) 0) (torusDeck (-1) 0 (-1)) (torusDeck 1 0 0) (torusDeck 0 0 1)
    - E (torusDeck 0 (-1) 0) (torusDeck (-1) 0 (-1)) (torusDeck 0 0 1) (torusDeck 1 0 0)
    - E (torusDeck 0 (-1) 0) (torusDeck (-1) 0 0) (torusDeck 0 1 (-1)) (torusDeck 1 0 0)
    - E (torusDeck 0 (-1) 0) (torusDeck (-1) 0 0) (torusDeck 0 0 (-1)) (torusDeck 0 1 0)
    + E (torusDeck 0 (-1) 0) (torusDeck (-1) 0 0) (torusDeck 0 0 (-1)) (torusDeck 0 0 1)
    - E (torusDeck 0 1 0) (torusDeck 0 (-1) 0) (torusDeck 1 0 0) (torusDeck 0 1 0)
    + E (torusDeck 0 1 0) (torusDeck 0 (-1) 0) (torusDeck 0 1 0) (torusDeck 1 0 0)
    + E (torusDeck 0 1 0) (torusDeck 1 0 0) (torusDeck (-1) (-1) 0) (torusDeck 1 0 0)
    + E (torusDeck 0 1 0) (torusDeck 1 0 0) (torusDeck 0 (-1) 0) (torusDeck 0 1 0)
    - E (torusDeck (-1) 0 0) (torusDeck 0 0 (-1)) (torusDeck 1 0 0) (torusDeck 0 1 0)
    + E (torusDeck (-1) 0 0) (torusDeck 0 0 (-1)) (torusDeck 0 1 0) (torusDeck 1 0 0)
    - E (torusDeck 1 0 0) (torusDeck (-1) (-1) 0) (torusDeck 1 0 0) (torusDeck 0 1 0)
    + E (torusDeck 1 0 0) (torusDeck (-1) (-1) 0) (torusDeck 0 1 0) (torusDeck 1 0 0)
    - E (torusDeck 1 0 0) (torusDeck (-1) 0 0) (torusDeck 0 (-1) 0) (torusDeck 0 1 0)
    + E (torusDeck 0 1 0) (torusDeck 0 (-1) 0) (torusDeck (-1) 0 0) (torusDeck 1 0 0)

theorem double_degree (C : Deck→Deck→Deck→A) (closed : ∀g h k l,cob3 C g h k l=0) (norm : normalized C) :
    torusCycle C=2 • chain C := by
  have total := twoSheets.transfer C closed
  rw [show Fintype.card (ZMod 2)=2 by decide] at total
  have sum2 (f : ZMod 2→A) : (∑i,f i)=f 0+f 1 := by
    rw [show (Finset.univ:Finset (ZMod 2))={0,1} by decide]
    simp
  rw [sum2] at total
  have zero : filling (cob3 C)=0 := by simp [filling,closed]
  obtain ⟨n₁,n₂,n₃⟩:=norm
  have eq : chain (twoSheets.upstairs C 0)+chain (twoSheets.upstairs C 1)-torusCycle C=filling (cob3 C) := by
    change (- C (torusDeck (-1) 0 0) (torusDeck 0 (-1) 0) (torusDeck 1 1 (-1))
    + C (torusDeck 0 (-1) 0) (torusDeck (-1) 0 0) (torusDeck 1 1 (-1))
    - C (torusDeck (-1) 0 0) (torusDeck 1 0 (-1)) (torusDeck 0 1 0)
    + C (torusDeck 0 (-1) 0) (torusDeck 0 1 (-1)) (torusDeck 1 0 0)
    - C (torusDeck 0 0 (-1)) (torusDeck 1 0 0) (torusDeck 0 1 0)
    + C (torusDeck 0 0 (-1)) (torusDeck 0 1 0) (torusDeck 1 0 0)) + (- C (torusDeck 1 0 0) (torusDeck 0 1 0) (torusDeck (-1) (-1) 0)
    + C (torusDeck 0 1 0) (torusDeck 1 0 0) (torusDeck (-1) (-1) 0)
    - C (torusDeck 1 0 0) (torusDeck (-1) 0 0) (torusDeck 0 (-1) 0)
    + C (torusDeck 0 1 0) (torusDeck 0 (-1) 0) (torusDeck (-1) 0 0)
    - C (torusDeck 0 0 0) (torusDeck (-1) 0 0) (torusDeck 0 (-1) 0)
    + C (torusDeck 0 0 0) (torusDeck 0 (-1) 0) (torusDeck (-1) 0 0)) - torusCycle C=filling (cob3 C)
    unfold torusCycle filling cob3
    norm_num only [torus_mul,torus_zero,n₁,n₂,n₃]
    abel
  rw [zero,total] at eq
  exact (sub_eq_zero.mp eq).symm

end OM5.BundleMapping
