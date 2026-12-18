module
public import OM5.BundleLevel

/-! The Cartan trace as an actual sum of 240 products of root
evaluations and the index of each rank-two factor. -/
@[expose] public noncomputable section
namespace OM5.BundleLevel
open WallColour

def evalRoot (r : Coord) (x : Fin 8→ℝ) : ℝ := (∑ i,(r i:ℝ)*x i)/2

private theorem polarize (rs : List Coord) (x y : Fin 8→ℝ) :
    (rs.map (fun r=>evalRoot r x*evalRoot r y)).sum =
      (∑ i,∑ j,(((rs.map (fun r=>r i*r j)).sum:ℤ):ℝ)*x i*y j)/4 := by
  induction rs with
  | nil => simp
  | cons r rs ih =>
    simp only [List.map_cons,List.sum_cons,ih,Int.cast_add,Int.cast_mul,add_mul,Finset.sum_add_distrib]
    unfold evalRoot
    rw [add_div]
    congr 1
    rw [div_mul_div_comm]
    norm_num
    simp only [Finset.sum_mul,Finset.mul_sum]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i _
    apply Finset.sum_congr rfl
    intro j _
    ring

theorem root_trace (x y : Fin 8→ℝ) :
    (roots.map (fun r=>evalRoot r x*evalRoot r y)).sum/30=2*∑ i,x i*y i := by
  rw [polarize,div_div]
  simpa only [adjointTrace,moment,show (4:ℝ)*30=120 by norm_num] using trace_normalization x y

def coroot (r : Coord) (i : Fin 8) : ℝ := (r i:ℝ)/2
theorem root_pair (r s : Coord) : (∑ i,coroot r i*coroot s i)=(dot r s:ℝ)/4 := by
  simp [dot,coroot,Finset.sum_div,Fin.sum_univ_succ];ring

/-- diag(a,−a+b,−b) expressed in the two simple coroots of factor i. -/
def embedCartan (i : Fin 4) (a b : ℝ) (j : Fin 8) := a*coroot (simpleA i) j+b*coroot (simpleB i) j
theorem factor_trace (i j : Fin 4) (a b c d : ℝ) :
    adjointTrace (embedCartan i a b) (embedCartan j c d)=
      if i=j then 2*(a*c+(-a+b)*(-c+d)+b*d) else 0 := by
  have h (X Y : Coord) (s t : ℝ) :
      (∑ k,s*coroot X k*(t*coroot Y k))=s*t*((dot X Y:ℝ)/4) := by
    rw [←root_pair,Finset.mul_sum]
    apply Finset.sum_congr rfl;intro k _;ring
  have sym (X Y : Coord) : dot X Y=dot Y X := by simp only [dot,mul_comm]
  rw [trace_normalization]
  simp only [embedCartan,add_mul,mul_add,Finset.sum_add_distrib,h]
  rw [sym (simpleB i) (simpleA j),(subsystem i).2.2 j |>.1,
    (subsystem i).2.2 j |>.2.1,(subsystem j).2.2 i |>.2.1,(subsystem i).2.2 j |>.2.2]
  by_cases eq : i=j
  · subst j;simp; ring
  · simp [eq,Ne.symm eq]

end OM5.BundleLevel
