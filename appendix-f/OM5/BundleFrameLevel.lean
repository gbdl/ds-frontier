module
public import OM5.BundleFrameGroup
public import OM5.BundleLevel

/-! The complete six-dimensional standard Cartan of the tri-matrix
model, with its level compared directly to the 240-root E8 computation. -/
@[expose] public noncomputable section
namespace OM5.BundleFrame.Level
open Matrix BundleLevel BundleFrame.Weyl
set_option backward.isDefEq.respectTransparency false

abbrev Parameters := I₃→ℝ
abbrev HCartan := I₃→I₃→ℝ

/-- A multiple of each simple coroot in each of the three A₂ factors.
The diagonal entries range over every real traceless diagonal matrix. -/
def cartan (s t : Parameters) : HCartan := fun i=>![s i,-s i+t i,-t i]

theorem cartan_exhausts (h : HCartan) (tr : ∀i,∑j,h i j=0) :
    cartan (fun i=>h i 0) (fun i=> -h i 2)=h := by
  funext i j;have zero:=tr i
  simp [Fin.sum_univ_succ] at zero
  fin_cases j <;> simp [cartan] <;> linarith

/-- The weight of a matrix entry in slot i under left and right SU(3). -/
def weight27 (h : HCartan) (k : (I₃×I₃)×I₃) := h k.2 k.1.1-h (k.2+1) k.1.2

def trace27 (h k : HCartan) := ∑i,∑a,∑b,(h i a-h (i+1) b)*(k i a-k (i+1) b)

theorem actual_trace (h k : HCartan) :
    ((diagonal (weight27 h):Matrix ((I₃×I₃)×I₃) ((I₃×I₃)×I₃) ℝ)*diagonal (weight27 k)).trace=trace27 h k := by
  rw [diagonal_mul_diagonal,trace_diagonal]
  change (∑p : I₉×I₃,weight27 h p*weight27 k p)=_
  rw [Fintype.sum_prod_type,Finset.sum_comm]
  apply Finset.sum_congr rfl;intro i _
  rw [Fintype.sum_prod_type];rfl

/-- The concrete E8 roots in BundleLevel are stored with doubled coordinates. -/
def embedCartan (s t : Parameters) (a : Fin 8) : ℝ := (∑ i : I₃,
    (s i*(simpleA i.succ a:ℝ)+t i*(simpleB i.succ a:ℝ)))/2

theorem trace27_fundamental (s t u v : Parameters) :
    trace27 (cartan s t) (cartan u v)=6*∑i,∑j,cartan s t i j*cartan u v i j := by
  simp [trace27,cartan,Fin.sum_univ_succ];ring

/-- On the entire E6 Cartan the invariant used for the numerical period
is Tr₂₇/6=Tr₂₄₈/60. The manuscript's tr is Tr₂₄₈/30. -/
theorem e8_normalization (s t u v : Parameters) :
    trace27 (cartan s t) (cartan u v)/6=
      adjointTrace (embedCartan s t) (embedCartan u v)/2 := by
  rw [trace27_fundamental,trace_normalization]
  simp [embedCartan,cartan,simpleA,simpleB,Fin.sum_univ_succ];ring

end OM5.BundleFrame.Level
