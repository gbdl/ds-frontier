module
public import OM5.BundleCanonicalChern
public import OM5.BundleRootTrace

/-! The primitive E8 quadratic form restricted to the magnetic Cartan
and the ordered cup expression in genuine finite line Chern classes.
The comparison of the polarized squares retains its integral correction,
which matters at the prime two. -/
@[expose] public noncomputable section
namespace OM5.BundleCanonical
open BundleMapping
set_option backward.isDefEq.respectTransparency false

theorem magnetic_cartan (q : Fin 3→ℝ) (tr : ∑i,q i=0) :
    let v:=BundleLevel.embedCartan 0 (q 0) (-q 2)
    Lattice.pair Lattice.standard v v/2= -(q 0*q 1+q 0*q 2+q 1*q 2) := by
  intro v
  have e:=BundleLevel.factor_trace 0 0 (q 0) (-(q 2)) (q 0) (-(q 2))
  change BundleLevel.adjointTrace v v=_ at e
  rw [←Lattice.trace_basic,e,if_pos rfl]
  simp only [Fin.sum_univ_three] at tr
  rw [show q 1= -q 0-q 2 by linarith]
  ring

theorem traceless_chern (g h : Residue) : firstChern 0 g h+firstChern 1 g h+firstChern 2 g h=0 := by
  have tr (g : Residue) : mag 0 g+mag 1 g+mag 2 g=0 := by
    simp [mag,magneticNumerator,lines,coeff];ring
  have a:=line_bockstein 0 g h
  have b:=line_bockstein 1 g h
  have c:=line_bockstein 2 g h
  linarith only [a,b,c,tr g,tr h,tr (g*h)]

/-- The integral cup-one homotopy interchanging two degree-two cocycles. -/
def interchange (P Q : Residue→Residue→ℤ) (g h k : Residue) :=
  P (g*h) k*Q g h-P g (h*k)*Q h k

theorem interchange_boundary (P Q : Residue→Residue→ℤ)
    (p : ∀g h k,δ₂ P g h k=0) (q : ∀g h k,δ₂ Q g h k=0) (g h k l : Residue) :
    δ₃ (interchange P Q) g h k l=Q g h*P k l-P g h*Q k l := by
  have a:=p g (h*k) l;have b:=p (g*h) k l;have c:=p g h (k*l)
  have d:=q g h k;have e:=q h k l
  simp only [δ₃,δ₂,interchange,mul_assoc] at *
  linear_combination (Q h k)*a-(Q g h)*b-(Q k l)*c+(P (g*(h*k)) l)*d+(P g (h*(k*l)))*e

def magneticCorrection (g h k : Residue) :=
  interchange (firstChern 0) (firstChern 1) g h k+interchange (firstChern 0) (firstChern 2) g h k+
  interchange (firstChern 1) (firstChern 2) g h k

theorem magnetic_square (a b c d : Residue) :
    -2*magIntegral a b c d=(∑i,firstChern i a b*firstChern i c d)+δ₃ magneticCorrection a b c d := by
  have x:=interchange_boundary _ _ (first_closed 0) (first_closed 1) a b c d
  have y:=interchange_boundary _ _ (first_closed 0) (first_closed 2) a b c d
  have z:=interchange_boundary _ _ (first_closed 1) (first_closed 2) a b c d
  have tr:=traceless_chern a b
  simp only [δ₃,magneticCorrection,magIntegral,Fin.sum_univ_three] at *
  linear_combination -x-y-z-(firstChern 0 c d+firstChern 1 c d+firstChern 2 c d)*tr

end OM5.BundleCanonical
