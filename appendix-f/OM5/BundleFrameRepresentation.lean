module
public import OM5.BundleFrameBlockPeriod
public import Mathlib.Data.Matrix.Basis

/-! The three bifundamental blocks give a faithful representation of the
central quotient SU(3)³/μ₃. This is a representation of H, whose ambient
matrix group also admits the periodicizing path. -/
@[expose] public noncomputable section
namespace OM5.BundleFrame.Weyl
open Matrix BundleProjector PhysicalWall BundleHolonomy
open scoped Matrix Kronecker
set_option backward.isDefEq.respectTransparency false

def blocks : Triple →* (I₃→Mat I₉) where
  toFun g i := (g i : Mat I₃) ⊗ₖ (g (i+1):Mat I₃).map (starRingEnd ℂ)
  map_one' := by funext i;change (1:Mat I₃) ⊗ₖ (1:Mat I₃).map (starRingEnd ℂ)=1;simp [Matrix.map_one]
  map_mul' g h := by
    funext i
    change ((g i: Mat I₃)*(h i:Mat I₃)) ⊗ₖ ((g (i+1):Mat I₃)*(h (i+1):Mat I₃)).map (starRingEnd ℂ)=_
    rw [Matrix.map_mul,Matrix.mul_kronecker_mul];rfl

def coordinates (A : Mat I₃) (i : I₉) := A i.1 i.2

theorem blocks_act (g : Triple) (i : I₃) (A : Mat I₃) : blocks g i *ᵥ coordinates A=
    coordinates ((g i:Mat I₃)*A*(g (i+1):Mat I₃)ᴴ) := by
  funext j
  change ∑k : I₉,((g i).val j.1 k.1*star ((g (i+1)).val j.2 k.2))*A k.1 k.2=_
  simp only [coordinates,Matrix.mul_apply,conjTranspose_apply,Finset.sum_mul,Fintype.sum_prod_type]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro a _
  apply Finset.sum_congr rfl
  intro b _
  ring

theorem central_blocks : centralSubgroup≤blocks.ker := by
  apply Subgroup.zpowers_le.mpr
  change blocks diagonalZ=1
  funext i
  change (Z:Mat I₃) ⊗ₖ (Z:Mat I₃).map (starRingEnd ℂ)=1
  have h : ((zeta • (1:Mat I₃)).map (starRingEnd ℂ))=star zeta • (1:Mat I₃) := by
    ext a b;by_cases e : a=b <;> simp [Matrix.map_apply,Matrix.one_apply,e]
  rw [Z_scalar,h,Matrix.smul_kronecker,Matrix.kronecker_smul,Matrix.one_kronecker_one,
    smul_smul,unitz,one_smul]

theorem blocks_kernel : centralSubgroup=blocks.ker := by
  refine le_antisymm central_blocks ?_
  intro g hg
  have identity : blocks g=1 := hg
  have intertwine (i : I₃) (A : Mat I₃) : (g i : Mat I₃)*A=A*(g (i+1):Mat I₃) := by
    have act := blocks_act g i A
    rw [identity] at act
    change (1:Mat I₉)*ᵥ coordinates A=_ at act
    rw [one_mulVec] at act
    have m : A=(g i : Mat I₃)*A*(g (i+1):Mat I₃)ᴴ := Matrix.ext (fun a b=>congrFun act (a,b))
    have un : (g (i+1):Mat I₃)ᴴ*(g (i+1):Mat I₃)=1 :=
      Matrix.mem_unitaryGroup_iff'.mp (Matrix.mem_specialUnitaryGroup_iff.mp (g (i+1)).property).1
    calc _=((g i : Mat I₃)*A)*((g (i+1):Mat I₃)ᴴ*(g (i+1):Mat I₃)) := by rw [un,mul_one]
         _=_ := by rw [←mul_assoc,←m]
  have same (i : I₃) : g i=g (i+1) := Subtype.ext (by simpa using intertwine i 1)
  have equal (i : I₃) : g i=g 0 := by
    fin_cases i
    · rfl
    · exact (same 0).symm
    · exact same 2
  let scalarEntry := (g 0).val 0 0
  have scalar : (g 0:Mat I₃)=scalarEntry • 1 := by
    ext a b
    have e := congrArg (fun M : Mat I₃=> M a 0) (intertwine 0 (single b 0 1))
    rw [←same 0] at e
    change ((g 0:Mat I₃)*(single b 0 (1:ℂ) : Mat I₃)) a 0=((single b 0 (1:ℂ) : Mat I₃)*(g 0:Mat I₃)) a 0 at e
    rw [mul_single_apply_same,mul_one] at e
    by_cases ab : a=b
    · subst b;simpa only [single_mul_apply_same,one_mul,Matrix.smul_apply,Matrix.one_apply_eq,smul_eq_mul,mul_one] using e
    · simpa only [single_mul_apply_of_ne _ _ _ _ _ ab,Matrix.smul_apply,Matrix.one_apply_ne ab,smul_zero] using e
  have root : scalarEntry^3=1 := by
    have d := (Matrix.mem_specialUnitaryGroup_iff.mp (g 0).property).2
    rw [scalar,Matrix.det_smul,Matrix.det_one,mul_one] at d;exact d
  obtain ⟨k,_,hk⟩ := zeta_root.eq_pow_of_pow_eq_one root
  have power : g 0=Z^k := by
    apply Subtype.ext;change (g 0).val=(Z:Mat I₃)^k
    rw [scalar,Z_scalar,smul_pow,hk,one_pow]
  have h : g=diagonalZ^k := funext fun i=>(equal i).trans power
  rw [h];exact centralSubgroup.pow_mem (Subgroup.mem_zpowers _) k

def representation : H →* (I₃→Mat I₉) := QuotientGroup.lift centralSubgroup blocks central_blocks

theorem faithful : Function.Injective representation :=
  (QuotientGroup.injective_lift_iff centralSubgroup blocks central_blocks).mpr blocks_kernel

theorem edge_blocks (i : I₃) :
    representation (mapH du) i=clockBlock ∧ representation (mapH sv) i=shiftBlock := by
  constructor
  · rfl
  · change cycle ⊗ₖ cycle.map (starRingEnd ℂ)=cycle ⊗ₖ cycle
    congr 1;ext a b;fin_cases a <;> fin_cases b <;> simp [cycle]

end OM5.BundleFrame.Weyl
