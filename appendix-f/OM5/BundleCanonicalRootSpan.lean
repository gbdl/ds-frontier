module
public import OM5.BundleCanonicalTriple

/-! The conventional even/half-integer description of the E8 lattice
equals the integer span of the 240 doubled roots actually used in the
centralizer and normalization computations. -/
@[expose] public section
namespace OM5.BundleCanonical.Lattice
open WallColour
def rootSpan := AddSubgroup.closure {r:Coord | r∈roots}

private theorem differences (i : Fin 8) : pairRoot i 7 false true∈rootSpan := by
  by_cases h : i=7
  · subst i
    have z : pairRoot 7 7 false true=0 := by decide
    rw [z];exact rootSpan.zero_mem
  · apply AddSubgroup.subset_closure
    exact (show ∀i : Fin 8,i≠7→pairRoot i 7 false true∈roots by decide +kernel) i h

private def endVector : Coord := pairRoot 6 7 false false-pairRoot 6 7 false true

private theorem endpoint : endVector∈rootSpan := by
  apply rootSpan.sub_mem _ (differences 6)
  apply AddSubgroup.subset_closure
  decide +kernel

private theorem even_lattice (v : Coord) (n : ℤ) (sum : ∑i,v i=2*n) :
    (fun j=>2*v j)∈rootSpan := by
  let d (i : Fin 8) : Coord := v i • pairRoot i 7 false true
  have mem : (∑i,d i)+n • endVector∈rootSpan :=
    rootSpan.add_mem (rootSpan.sum_mem (fun i _=>rootSpan.zsmul_mem (differences i) (v i)))
      (rootSpan.zsmul_mem endpoint n)
  have edge : ∀i,endVector i=if i=7 then 4 else 0 := by decide
  have atIndex (i j : Fin 8) : d i j=(if j=i then 2*v i else 0)+(if j=7 then -2*v i else 0) := by
    change v i * pairRoot i 7 false true j=_
    simp only [pairRoot,WallColour.sign,Bool.false_eq_true,ite_false,ite_true,mul_add,mul_ite,mul_zero]
    split <;> split <;> ring
  have eq : (∑i,d i)+n • endVector=fun j=>2*v j := by
    funext j
    have endTerm : (n • endVector) j=n*endVector j := rfl
    simp only [Pi.add_apply,Finset.sum_apply,atIndex,Finset.sum_add_distrib,endTerm,edge]
    rw [Finset.sum_ite_eq Finset.univ j (fun i=>2*v i)]
    simp only [Finset.mem_univ,ite_true]
    by_cases k : j=7
    · simp only [k,ite_true,←Finset.mul_sum,sum];ring
    · simp [k]
  rw [←eq];exact mem

theorem generated : cocharacters=rootSpan := by
  apply le_antisymm
  · intro r hr
    let e:=r 0%2
    let v (i : Fin 8) := r i/2
    have h (i : Fin 8) : r i=2*v i+e := by have t:=hr.1 i;dsimp only [v,e];omega
    have s :=hr.2
    have sum : (∑i,r i)=2*(∑i,v i)+8*e := by
      simp_rw [h,Finset.sum_add_distrib,←Finset.mul_sum];simp [nsmul_eq_mul]
    have n : ∃n:ℤ,∑i,v i=2*n := ⟨(∑i,v i)/2,by omega⟩
    obtain ⟨n,hn⟩:=n
    have ones : (fun _:Fin 8=>(1:ℤ))∈rootSpan := by apply AddSubgroup.subset_closure;decide +kernel
    have eq : r=(fun i=>2*v i)+e • (fun _:Fin 8=>(1:ℤ)) := by funext i;simpa using h i
    rw [eq];exact rootSpan.add_mem (even_lattice v n hn) (rootSpan.zsmul_mem ones e)
  · unfold rootSpan
    rw [AddSubgroup.closure_le]
    intro r hr;exact roots_integral r hr

end OM5.BundleCanonical.Lattice
