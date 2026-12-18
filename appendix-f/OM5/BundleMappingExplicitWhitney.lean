module
public import OM5.BundleMappingExplicitCertificate

/-! Differential cochain products for a flat line with an additive
real logarithm. Both orders of the product are computed. An explicit
two-cochain identifies the resulting ordered Whitney expression for
three Chern roots with twice the determinant product, up to coboundary.
This is the flat-input part of the differential cup formula; the
curvature/wedge correction is zero when either form input is zero. -/
@[expose] public noncomputable section
namespace OM5.BundleMapping

/-- Integral cocycle, real edge logarithm and integrated curvature of
a differential degree-two cochain, in the convention δh=ω−c. -/
structure DifferentialTwo where
  c : Deck→Deck→ℤ
  h : Deck→ℝ
  ω : Deck→Deck→ℝ
  integral_closed : ∀g h k,d2 c g h k=0
  compatible : ∀g k,cob1 h g k=ω g k-c g k

theorem electric_add (g h : Deck) : electricLog (g*h)=electricLog g+electricLog h := by
  have e:=electric_closed g h;unfold cob1 at e;linarith

/-- The real degree-three component of D·L for an electric flat input
L=(0,ℓ,0) is c_D∪ℓ. For L·D it is ℓ∪ω_D. -/
def rightFlat (D : DifferentialTwo) (g h k : Deck) := (D.c g h:ℝ)*electricLog k
def leftFlat (D : DifferentialTwo) (g h k : Deck) := electricLog g*D.ω h k

/-- The first term exchanges a closed integral two-cochain with a closed
real one-cochain. The second term changes the integral representative to
the curvature representative. -/
def orderCorrection (D : DifferentialTwo) (g h : Deck) :=
  (D.c g h:ℝ)*electricLog (g*h)+electricLog g*D.h h

theorem flat_order_boundary (D : DifferentialTwo) (g h k : Deck) :
    rightFlat D g h k-leftFlat D g h k=d2 (orderCorrection D) g h k := by
  have hc : (D.c h k:ℝ)-(D.c (g*h) k:ℝ)+(D.c g (h*k):ℝ)-(D.c g h:ℝ)=0 := by
    exact_mod_cast D.integral_closed g h k
  have compat:=D.compatible h k
  unfold cob1 at compat
  unfold rightFlat leftFlat d2 orderCorrection
  simp only [electric_add]
  linear_combination -(electricLog g+electricLog h+electricLog k)*hc + electricLog g*compat

/-- The square of the actual electric class vanishes as a differential
cup representative: its Bockstein and its curvature are both zero. -/
def electricTwo : DifferentialTwo where
  c := fun _ _=>0
  h := electricLog
  ω := fun _ _=>0
  integral_closed _ _ _ := by simp [d2]
  compatible g h := by rw [electric_closed];simp

theorem electric_square (g h k : Deck) :
    rightFlat electricTwo g h k=0 ∧ leftFlat electricTwo g h k=0 := by simp [rightFlat,leftFlat,electricTwo]

/-- Expanding (x_i+L)(x_j+L)−x_i x_j in its original order for
the pairs 01,02,12. The three L² terms are zero by electric_square. -/
def whitneyCross (R : Fin 3→DifferentialTwo) (g h k : Deck) :=
  (rightFlat (R 0) g h k+leftFlat (R 1) g h k)+
  (rightFlat (R 0) g h k+leftFlat (R 2) g h k)+
  (rightFlat (R 1) g h k+leftFlat (R 2) g h k)

def whitneyBoundary (R : Fin 3→DifferentialTwo) (g h : Deck) :=
  orderCorrection (R 1) g h+2*orderCorrection (R 2) g h

theorem whitney_chain_identity (R : Fin 3→DifferentialTwo) (g h k : Deck) :
    -whitneyCross R g h k=
    -(2*((R 0).c g h+(R 1).c g h+(R 2).c g h:ℤ):ℝ)*electricLog k+
    d2 (whitneyBoundary R) g h k := by
  have one:=flat_order_boundary (R 1) g h k
  have two:=flat_order_boundary (R 2) g h k
  unfold whitneyCross whitneyBoundary
  unfold d2 at one two ⊢
  unfold rightFlat at one two ⊢
  push_cast
  linear_combination one+2*two

/-- The degree-two determinant data can use any real edge logarithm;
the integral defect is fixed by the actual equal-determinant lift. -/
def determinantTwo (b : Deck→ℝ) : DifferentialTwo where
  c := fun g h=> -multiplier g h
  h := b
  ω := fun g h=> cob1 b g h - (multiplier g h:ℝ)
  integral_closed g h k := by
    have m:=multiplier_closed g h k;unfold d2 at m ⊢;dsimp only;omega
  compatible g h := by push_cast;ring

/-- If the three roots sum to the determinant integral cocycle up to an
integer coboundary, the ordered differential Whitney change is the mixed
wall cocycle modulo an explicit real coboundary and integral values.
No equal-determinant curvature or choice of logarithm enters the period. -/
theorem whitney_period (R : Fin 3→DifferentialTwo) (q : Deck→ℤ)
    (roots : ∀g h,(R 0).c g h+(R 1).c g h+(R 2).c g h= -multiplier g h+cob1 q g h) :
    chain (fun g h k=>(↑(-whitneyCross R g h k):Turns))=chain mixed := by
  let B (g h : Deck) := whitneyBoundary R g h-2*(q g:ℝ)*electricLog h
  have eq (g h k : Deck) : (↑(-whitneyCross R g h k):Turns)=mixed g h k+toTurns (d2 B g h k) := by
    rw [←determinant_mixed g h k 0,whitney_chain_identity,roots]
    unfold determinantChange
    rw [determinant_defect,electric_closed]
    change _= _+(↑(d2 B g h k):Turns)
    rw [←AddCircle.coe_add];congr 1
    unfold B d2 cob1
    dsimp only;rw [electric_add];push_cast;ring
  have h : chain (fun g h k=>(↑(-whitneyCross R g h k):Turns))=
      chain mixed+chain (d2 (fun i j=>toTurns (B i j))) := by
    unfold chain;simp_rw [eq]
    simp only [d2,map_sub,map_add];abel
  rw [h,cycle,add_zero]

end OM5.BundleMapping
