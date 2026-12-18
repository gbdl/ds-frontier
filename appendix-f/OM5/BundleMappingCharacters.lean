module
public import OM5.BundleMappingTorus

/-! Lift independence of the flat cup and the character on the mapping
torus. The integer correction is itself evaluated on the geometric cycle. -/
@[expose] public noncomputable section
namespace OM5.BundleMapping
open PhysicalWall

def cob1 {A : Type*} [AddCommGroup A] (f : Deck→A) (g h : Deck) := f h-f (g*h)+f g

def cob3 {A : Type*} [AddCommGroup A] (C : Deck→Deck→Deck→A) (g h k l : Deck) :=
  C h k l-C (g*h) k l+C g (h*k) l-C g h (k*l)+C g h k

/-- The real cup of the flat logarithm and the integral Bockstein is a
cocycle modulo integers. The coboundary upstairs is the product of the
two integral Bockstein cocycles. -/
theorem cup_coboundary (a b : Weight) (t : ℝ) (g h k l : Deck) :
    cob3 (cup a b t) g h k l=(bock a g h*bock b k l:ℤ) := by
  have x:=lift_delta a t g h
  have y:=bock_closed b h k l
  unfold d2 at y
  have yr : (bock b k l:ℝ)-(bock b (h*k) l:ℝ)+(bock b h (k*l):ℝ)-(bock b h k:ℝ)=0 := by exact_mod_cast y
  unfold cob3 cup;push_cast
  linear_combination (bock b k l:ℝ)*x - (lift a t g)*yr

private theorem lift_by_cob (a : Weight) (t : ℝ) (q : Deck→ℤ) (g h k : Deck) :
    lift a t g*↑(cob1 q h k:ℤ)= (bock a g h:ℝ)*q k-d2 (fun g h=>lift a t g*(q h:ℝ)) g h k := by
  unfold cob1 d2; push_cast
  linear_combination (q k:ℝ)*(lift_delta a t g h)

private theorem chain_sub (f h : Deck→Deck→Deck→ℝ) :
    chain (fun g x y=>f g x y-h g x y)=chain f-chain h := by unfold chain;ring

private theorem chain_add (f h : Deck→Deck→Deck→ℝ) :
    chain (fun g x y=>f g x y+h g x y)=chain f+chain h := by unfold chain;ring

private theorem cast_chain (f : Deck→Deck→Deck→ℤ) :
    chain (fun g h k=>(f g h k:ℝ))=↑(chain f) := by simp [chain]

theorem logarithm_independence (a b : Weight) (t : ℝ) (p q : Deck→ℤ) :
    samePeriod
      (chain (fun g h k=>(lift a t g+p g)*(bock b h k+cob1 q h k:ℤ)))
      (chain (cup a b t)) := by
  let corr (g h k : Deck) := p g*(bock b h k+cob1 q h k)+bock a g h*q k
  refine ⟨chain corr,?_⟩
  have point (g h k : Deck) :
      (lift a t g+p g)*(bock b h k+cob1 q h k:ℤ)=
      (cup a b t g h k+(corr g h k:ℝ))-d2 (fun i j=>lift a t i*(q j:ℝ)) g h k := by
    dsimp only [cup,corr]
    push_cast
    linear_combination lift_by_cob a t q g h k
  simp_rw [point]
  rw [chain_sub,cycle,sub_zero,chain_add,cast_chain]

/-- All three pairs can choose independent integer logarithm changes,
so the predicted three-line class survives arbitrary choices of lifts
for the individual line holonomies. -/
def liftedC2 (j : ℤ) (t : Fin 3→ℝ) (p : Fin 3→Deck→ℤ) :=
  let eval (i k : Fin 3) := chain (fun g h r=>(lift (lines j i) (t i) g+p i g)*(bock (lines j k) h r+cob1 (p k) h r:ℤ))
  eval 0 1+eval 0 2+eval 1 2

theorem independent_c2 (j : ℤ) (t : Fin 3→ℝ) (p : Fin 3→Deck→ℤ) :
    samePeriod (liftedC2 j t p) ((j:ℝ)/2) := by
  obtain ⟨a,A⟩ := logarithm_independence (lines j 0) (lines j 1) (t 0) (p 0) (p 1)
  obtain ⟨b,B⟩ := logarithm_independence (lines j 0) (lines j 2) (t 0) (p 0) (p 2)
  obtain ⟨c,C⟩ := logarithm_independence (lines j 1) (lines j 2) (t 1) (p 1) (p 2)
  use a+b+c
  rw [←magnetic_pairing j t];unfold flatC2 liftedC2;push_cast at A B C ⊢
  linarith only [A,B,C]

end OM5.BundleMapping
