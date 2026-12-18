module
public import OM5.BundleFrameLevel

/-! The 27 eigenvalues of each compensating logarithm, displayed as
weights of explicit standard A₂³ Cartan elements under one permutation. -/
@[expose] public noncomputable section
namespace OM5.BundleFrame.Level
open Matrix BundleProjector Cubic Weyl
set_option backward.isDefEq.respectTransparency false

def permute (p : Index) : Index := (![![![((0,0),0),((0,0),1),((0,0),2)],![((0,1),1),((1,0),0),((1,1),2)],![((1,0),2),((0,1),2),((2,2),2)]],![![((0,2),1),((1,1),1),((2,0),1)],![((2,2),0),((2,1),1),((1,2),2)],![((2,1),0),((0,2),2),((1,0),1)]],![![((2,0),2),((2,2),1),((0,2),0)],![((1,2),0),((2,0),0),((0,1),0)],![((1,1),0),((1,2),1),((2,1),2)]]] : I₃→I₃→I₃→Index) p.1.1 p.1.2 p.2

def unpermute (p : Index) : Index := (![![![((0,0),0),((0,0),1),((0,0),2)],![((2,1),2),((0,1),0),((0,2),1)],![((2,0),2),((1,0),0),((1,2),1)]],![![((0,1),1),((1,2),2),((0,2),0)],![((2,2),0),((1,0),1),((0,1),2)],![((2,1),0),((2,2),1),((1,1),2)]],![![((2,1),1),((1,0),2),((2,0),0)],![((1,2),0),((1,1),1),((2,2),2)],![((1,1),0),((2,0),1),((0,2),2)]]] : I₃→I₃→I₃→Index) p.1.1 p.1.2 p.2

def sixth (p : Index) : Fin 6 := (![![![1,4,4],![2,5,2],![3,3,3]],![![5,5,5],![1,4,4],![3,0,0]],![![0,0,3],![0,0,0],![3,0,0]]] : I₃→I₃→I₃→Fin 6) p.1.1 p.1.2 p.2

def permutation : Index ≃ Index :=
  ⟨permute,unpermute,by decide +kernel,by decide +kernel⟩

def hX : Fin 3→Fin 3→ℤ := ![![-1,-1,2],![-1,-4,5],![-1,-1,2]]
def hY : Fin 3→Fin 3→ℤ := ![![1,-5,4],![1,-2,1],![1,-2,1]]

theorem spectra : ∀p : Index,
    let q := permute p
    3*BundleCubicWeights.wx p=hX q.2 q.1.1-hX (q.2+1) q.1.2 ∧
    3*BundleCubicWeights.wy p=hY q.2 q.1.1-hY (q.2+1) q.1.2 := by decide +kernel

def logCartan (u v : ℝ) : HCartan := fun i a=>(u*(hX i a:ℝ)+v*(hY i a:ℝ))/3
def eigenvalue (u v : ℝ) (k : Index) := u*(BundleCubicWeights.wx k:ℝ)+v*(BundleCubicWeights.wy k:ℝ)

theorem matched (u v : ℝ) (p : Index) :
    eigenvalue u v p=weight27 (logCartan u v) (permutation p) := by
  have x : 3*(BundleCubicWeights.wx p:ℝ)=(hX (permute p).2 (permute p).1.1:ℝ)-hX ((permute p).2+1) (permute p).1.2 := by exact_mod_cast (spectra p).1
  have y : 3*(BundleCubicWeights.wy p:ℝ)=(hY (permute p).2 (permute p).1.1:ℝ)-hY ((permute p).2+1) (permute p).1.2 := by exact_mod_cast (spectra p).2
  change _=(u* _+v*_)/3-(u*_+v*_)/3
  simp only [permutation,Equiv.coe_fn_mk] at *
  unfold eigenvalue;linear_combination (u*x+v*y)/3

theorem log_traceless (u v : ℝ) (i : I₃) : ∑j,logCartan u v i j=0 := by
  fin_cases i <;> norm_num [logCartan,hX,hY,Fin.sum_univ_succ] <;> ring

def logEmbed (u v : ℝ) := embedCartan (fun i=>logCartan u v i 0) (fun i=> -logCartan u v i 2)

/-- This is the full matrix trace of two arbitrary linear combinations
of the actual periodicizing generators, expressed in real weight units. -/
theorem log_level (u v u' v' : ℝ) :
    ((diagonal (eigenvalue u v):Matrix Index Index ℝ)*diagonal (eigenvalue u' v')).trace/6=
      BundleLevel.adjointTrace (logEmbed u v) (logEmbed u' v')/2 := by
  rw [diagonal_mul_diagonal,trace_diagonal]
  simp_rw [matched]
  rw [Equiv.sum_comp permutation (fun p=>weight27 (logCartan u v) p*weight27 (logCartan u' v') p)]
  have h:=actual_trace (logCartan u v) (logCartan u' v')
  rw [diagonal_mul_diagonal,trace_diagonal] at h
  rw [h,←cartan_exhausts (logCartan _ _) (log_traceless u v),←cartan_exhausts (logCartan _ _) (log_traceless u' v')]
  exact e8_normalization .. 

end OM5.BundleFrame.Level
