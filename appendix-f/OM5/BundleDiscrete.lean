module
public import OM5.BundleWilson

/-! The three allowed choices of the diagonal Wilson line in the
actual quotient group. Equalities include the period-three lattice. -/
@[expose] public noncomputable section
namespace OM5.BundleHolonomy
open Matrix PhysicalWall

theorem phase_lattice (a b : ℝ) : phase a=phase b ↔ ∃ k : ℤ,a=b+3*k := by
  unfold phase
  rw [Complex.exp_eq_exp_iff_exists_int]
  constructor
  · rintro ⟨k,e⟩
    refine ⟨k,?_⟩
    have h:=congrArg Complex.im e
    simp [Complex.add_im,Complex.mul_im] at h
    apply (mul_right_inj' Real.pi_ne_zero).mp
    linarith only [h]
  · rintro ⟨k,rfl⟩
    exact ⟨k,by push_cast;ring⟩

theorem wilson_lattice (a b : ℝ) : mapH (wilson a)=mapH (wilson b) ↔ ∃k : ℤ,a=b+3*k := by
  constructor
  · intro eq
    obtain ⟨j,h⟩ := QuotientGroup.eq_iff_div_mem.mp eq
    have other := congrFun h 1
    change Z^j=(1:SU)/1 at other
    have first := congrFun h 0
    change Z^j=wilsonSU a/wilsonSU b at first
    rw [other,div_one] at first
    have m := div_eq_one.mp first.symm
    apply (phase_lattice a b).mp
    exact congrArg (fun g:SU=>(g:M) 0 0) m
  · rintro ⟨j,h⟩
    have e := (phase_lattice a b).mpr ⟨j,h⟩
    have f := (phase_lattice (-2*a) (-2*b)).mpr ⟨-2*j,by rw [h];push_cast;ring⟩
    have eq : wilsonSU a=wilsonSU b := by
      apply Subtype.ext
      change wilsonMatrix a=wilsonMatrix b
      unfold wilsonMatrix
      rw [e,f]
    simp [wilson,eq]

theorem choices (a : ℝ) :
    Commute (mapH sv) (mapH (wilson a)) ↔
    ∃i : Fin 3, mapH (wilson a)=mapH (wilson (i.val:ℝ)) := by
  rw [quantized]
  constructor
  · rintro ⟨k,rfl⟩
    let i : Fin 3 := ⟨(k%3).toNat,by omega⟩
    refine ⟨i,(wilson_lattice ..).mpr ⟨k/3,?_⟩⟩
    exact_mod_cast (show k=(i.val:ℤ)+3*(k/3) by dsimp [i];omega)
  · rintro ⟨i,h⟩
    obtain ⟨k,hk⟩ := (wilson_lattice ..).mp h
    exact ⟨i.val+3*k,by exact_mod_cast hk⟩

theorem distinct_choices {i j : Fin 3} (h : mapH (wilson (i.val:ℝ))=mapH (wilson (j.val:ℝ))) : i=j := by
  obtain ⟨k,e⟩ := (wilson_lattice ..).mp h
  have v : (i.val:ℤ) = j.val+3*k := by exact_mod_cast e
  apply Fin.ext;omega

end OM5.BundleHolonomy
