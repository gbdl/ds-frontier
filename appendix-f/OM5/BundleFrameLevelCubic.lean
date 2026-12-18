module
public import OM5.BundleFrameLevelWeights

/-! The relabeling of the compensator weights also respects the
polarization of the determinant cubic after unit phases on the 27 lines. -/
@[expose] public section
namespace OM5.BundleFrame.Level
open BundleCubicWeights (K P)
open BundleFrame.Cubic BundleFrame.Weyl Matrix
abbrev label := Index

/-- Traces of products of standard matrix units. -/
def oneTrace (p : label) : ℤ := if p.1.1=p.1.2 then 1 else 0
def twoTrace (p q : label) : ℤ := if p.1.2=q.1.1 ∧ q.1.2=p.1.1 then 1 else 0
def threeTrace (p q r : label) : ℤ := if p.1.2=q.1.1 ∧ q.1.2=r.1.1 ∧ r.1.2=p.1.1 then 1 else 0
def standardDet (p q r : label) : ℤ :=
  if p.2=q.2 ∧ q.2=r.2 then oneTrace p*oneTrace q*oneTrace r-oneTrace p*twoTrace q r-
    oneTrace q*twoTrace p r-oneTrace r*twoTrace p q+threeTrace p q r+threeTrace p r q else 0
def standardTerm (p q r : label) : ℤ :=
  if p.2=0 ∧ q.2=1 ∧ r.2=2 then threeTrace p q r else 0
def standardCoeff (p q r : label) := standardDet p q r-
  (standardTerm p q r+standardTerm p r q+standardTerm q p r+standardTerm q r p+
   standardTerm r p q+standardTerm r q p)

def inversePhase (k : Fin 6) : P := ![(1,0),(0,-1),(-1,-1),(-1,0),(0,1),(1,1)] k
def monomialEquality (p q r : label) : Prop :=
  BundleCubicWeights.integralCoeff p q r = (27*standardCoeff (permute p) (permute q) (permute r)) •
    inversePhase (sixth p+sixth q+sixth r)

instance (p q r : label) : Decidable (monomialEquality p q r) := by unfold monomialEquality;infer_instance

set_option maxRecDepth 40000 in
set_option maxHeartbeats 3000000 in
theorem monomial_equality : ∀p q r : label, monomialEquality p q r := by
  intro p
  rcases p with ⟨⟨a,b⟩,t⟩
  fin_cases a <;> fin_cases b <;> fin_cases t <;> decide +kernel

end OM5.BundleFrame.Level
