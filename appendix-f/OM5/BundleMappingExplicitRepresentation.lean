module
public import OM5.BundleMappingExplicitGlides

/-! Honest H=SU(3)^3/diagonal Z₃ representation on the smaller wall.
The common multiplier of the three SU(3) lifts is divided out only
after verifying the lifted matrices and the central residue. -/
@[expose] public noncomputable section
namespace OM5.BundleMapping
open PhysicalWall BundleHolonomy Matrix
open scoped Matrix

def centralRoot (p : Colour) : SU := Z^p.val

theorem centralRoot_matrix (p : Colour) : (centralRoot p:M)=rootValue p • 1 := by
  change (Z:M)^p.val=_
  rw [Z_scalar,smul_pow,one_pow];rfl

def reflectSU : SU := ⟨reflection, by
  apply mem_specialUnitaryGroup_iff.mpr
  constructor
  · apply mem_unitaryGroup_iff.mpr
    ext i j;fin_cases i <;> fin_cases j <;> simp [reflection,star_eq_conjTranspose,Matrix.mul_apply,Fin.sum_univ_succ,one_apply]
  · simp [reflection,det_fin_three]⟩

private theorem cancel_matrix {a b : M} (ha : a∈specialUnitaryGroup (Fin 3) ℂ)
    (hab : a*b∈specialUnitaryGroup (Fin 3) ℂ) : b∈specialUnitaryGroup (Fin 3) ℂ := by
  let A : SU:=⟨a,ha⟩
  have eq : (A⁻¹ : SU).val*a=1 := congrArg (fun u:SU=>(u:M)) (inv_mul_cancel A)
  have h:= (specialUnitaryGroup (Fin 3) ℂ).mul_mem A⁻¹.property hab
  change (A⁻¹ : SU).val*(a*b)∈_ at h
  simpa only [←mul_assoc,eq,one_mul] using h

private theorem root_twist {m : M} (hm : m∈specialUnitaryGroup (Fin 3) ℂ) (p : Colour) :
    rootValue p • m ∈ specialUnitaryGroup (Fin 3) ℂ := by
  have h:=(specialUnitaryGroup (Fin 3) ℂ).mul_mem (centralRoot p).property hm
  simpa [centralRoot_matrix,smul_mul] using h

private def goodWords : Subgroup Deck where
  carrier := {g | ∀i,blockWords g i ∈ specialUnitaryGroup (Fin 3) ℂ}
  one_mem' := by intro i;rw [block_identity];exact (1:SU).property
  mul_mem' := by
    intro g h hg hh i
    have eq := congrFun (blocks_mul g h) i
    change blockWords g i*blockWords h i=rootValue (multiplier g h:Colour) • blockWords (g*h) i at eq
    apply cancel_matrix (centralRoot (multiplier g h:Colour)).property
    rw [centralRoot_matrix,smul_mul,one_mul,←eq]
    exact (specialUnitaryGroup (Fin 3) ℂ).mul_mem (hg i) (hh i)
  inv_mem' := by
    intro g hg i
    apply cancel_matrix (hg i)
    have eq := congrFun (blocks_mul g g⁻¹) i
    rw [mul_inv_cancel,block_identity] at eq
    change blockWords g i*blockWords g⁻¹ i=rootValue (multiplier g g⁻¹:Colour) • (1:M) at eq
    rw [eq];exact root_twist (1:SU).property _

set_option maxHeartbeats 500000 in
private theorem axes_good : (⟨1,0,0⟩ : Deck)∈goodWords ∧ (⟨0,1,0⟩ : Deck)∈goodWords ∧ (⟨0,0,1⟩ : Deck)∈goodWords := by
  refine ⟨?_,?_,?_⟩ <;> intro i
  · rw [blocks_generators.1];fin_cases i
    · exact D.property
    · exact root_twist D.property 2
    · rw [←roots_one];exact root_twist D.property 1
  · rw [blocks_generators.2.1];fin_cases i <;> exact S.property
  · rw [blocks_generators.2.2.1];fin_cases i
    · exact root_twist reflectSU.property 2
    · change inverseShift*reflection∈_
      exact (specialUnitaryGroup (Fin 3) ℂ).mul_mem ((specialUnitaryGroup (Fin 3) ℂ).pow_mem S.property 2) reflectSU.property
    · change fibreShift*reflection∈_
      exact (specialUnitaryGroup (Fin 3) ℂ).mul_mem S.property reflectSU.property

private theorem all_axis (f : ℤ→Deck) (add : ∀a b,f (a+b)=f a*f b) (zero : f 0=1)
    (gen : f 1∈goodWords) (n : ℤ) : f n∈goodWords := by
  have pos (m : ℕ) : f m ∈ goodWords := by
    induction m with
    | zero => simpa only [Nat.cast_zero,zero] using goodWords.one_mem
    | succ m ih => rw [Nat.cast_succ,add];exact goodWords.mul_mem ih gen
  cases n with
  | ofNat n => exact pos n
  | negSucc n =>
    apply (goodWords.inv_mem_iff).mp
    have eq : f (.negSucc n) * f (n+1:ℕ)=1 := by rw [←add,show Int.negSucc n+(n+1:ℕ)=0 by omega,zero]
    rw [(inv_eq_of_mul_eq_one_right eq)];exact pos _

theorem blocks_unitary (g : Deck) (i : Fin 3) : blockWords g i∈specialUnitaryGroup (Fin 3) ℂ := by
  have u := all_axis (fun n=>⟨n,0,0⟩) (by intros;change _=compose _ _;simp [compose,sign]) rfl axes_good.1 g.u
  have v := all_axis (fun n=>⟨0,n,0⟩) (by intros;change _=compose _ _;simp [compose,sign]) rfl axes_good.2.1 g.v
  have s := all_axis (fun n=>⟨0,0,n⟩) (by intros;change _=compose _ _;simp [compose]) rfl axes_good.2.2 g.s
  have m:=goodWords.mul_mem (goodWords.mul_mem u v) s
  have e : (⟨g.u,0,0⟩:Deck)*⟨0,g.v,0⟩*⟨0,0,g.s⟩=g := by change compose (compose _ _) _=g;simp [compose,sign]
  rw [e] at m;exact m i

def suWords (g : Deck) : Triple := fun i=>⟨blockWords g i,blocks_unitary g i⟩

theorem lifted_law (g h : Deck) :
    suWords g*suWords h=diagonalZ^(multiplier g h:Colour).val*suWords (g*h) := by
  funext i;apply Subtype.ext
  change blockWords g i*blockWords h i=(centralRoot (multiplier g h:Colour):M)*blockWords (g*h) i
  rw [centralRoot_matrix,smul_mul,one_mul];exact congrFun (blocks_mul g h) i

def wallRepresentation : Deck→*H where
  toFun g := mapH (suWords g)
  map_one' := by
    have eq : suWords 1=1 := by funext i;apply Subtype.ext;exact congrFun block_identity i
    rw [eq];exact map_one _
  map_mul' g h := by
    have q := congrArg (QuotientGroup.mk' centralSubgroup) (lifted_law g h)
    simpa only [mapH,map_mul,map_pow,show QuotientGroup.mk' centralSubgroup diagonalZ=1 from diagonal_trivial,one_pow,one_mul] using q.symm

def constantFrame : Triple := ![1,S,S^2]

theorem generic_frame :
    suWords (torusDeck 1 0 0)=constantFrame*du*constantFrame⁻¹ ∧
    suWords (torusDeck 0 1 0)=sv ∧ suWords (torusDeck 0 0 1)=wz := by
  have sc : S^3=1 := by apply Subtype.ext;exact shift_data.1
  have si : S⁻¹=S^2 := inv_eq_of_mul_eq_one_right (by rw [←pow_succ',sc])
  have sj : (S^2)⁻¹=S := inv_eq_of_mul_eq_one_right (by rw [←pow_succ,sc])
  constructor
  · funext i;apply Subtype.ext
    change blockWords ⟨1,0,0⟩ i=((constantFrame i*D*(constantFrame i)⁻¹:SU):M)
    rw [blocks_generators.1]
    fin_cases i <;> simp [constantFrame,si,sj] <;> first
      | rfl
      | exact shift_data.2.1.symm
      | exact shift_data.2.2.1.symm
  · constructor <;> funext i <;> apply Subtype.ext
    · exact congrFun blocks_generators.2.1 i |>.trans (by fin_cases i <;> rfl)
    · exact congrFun blocks_generators.2.2.2 i |>.trans (by fin_cases i <;> rfl)

theorem generic_quotient_frame :
    wallRepresentation (torusDeck 1 0 0)=mapH constantFrame*mapH du*(mapH constantFrame)⁻¹ ∧
    wallRepresentation (torusDeck 0 1 0)=mapH constantFrame*mapH sv*(mapH constantFrame)⁻¹ ∧
    wallRepresentation (torusDeck 0 0 1)=mapH constantFrame*mapH wz*(mapH constantFrame)⁻¹ := by
  have v : Commute constantFrame sv := by
    show _*_= _*_ ;funext i;fin_cases i
    · exact (one_mul S).trans (mul_one S).symm
    · rfl
    · exact (Commute.refl S |>.pow_left 2).eq
  have w : Commute constantFrame wz := by
    show _*_= _*_ ;funext i;fin_cases i
    · exact (one_mul Z).trans (mul_one Z).symm
    · exact (mul_one S).trans (one_mul S).symm
    · exact (mul_one (S^2)).trans (one_mul (S^2)).symm
  have keep (f : Triple) (c : Commute constantFrame f) : constantFrame*f*constantFrame⁻¹=f := by rw [c.eq,mul_assoc,mul_inv_cancel,mul_one]
  change mapH (suWords _)=_ ∧ mapH (suWords _)=_ ∧ mapH (suWords _)=_
  simp only [mapH,←map_inv,←map_mul,generic_frame.1,generic_frame.2.1,generic_frame.2.2,keep sv v,keep wz w];trivial

theorem small_holonomy : wallRepresentation ⟨0,0,1⟩ =mapH (suWords ⟨0,0,1⟩) ∧
    (fun i=>(suWords ⟨0,0,1⟩ i:M))=(fun i=>changeFrame (rawReturn i)) := ⟨rfl,return_basis.2.2.symm⟩

theorem mapping_klein (g : Deck) : wallRepresentation (tripleU g)=wallRepresentation (kleinProjection g) := by
  apply congrArg mapH;funext i;apply Subtype.ext;exact congrFun (block_factor g) i

end OM5.BundleMapping
