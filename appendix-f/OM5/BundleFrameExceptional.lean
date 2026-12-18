module
public import OM5.BundleFrameCubic
public import OM5.BundleCubicTorus

/-! Explicit phase functions inside the compact determinant-cubic
stabilizer. The phases give the compensating frame g=K⁻¹. -/
@[expose] public noncomputable section
namespace OM5.BundleFrame.Exceptional
open Matrix BundleProjector Cubic Weyl
open scoped Matrix
set_option backward.isDefEq.respectTransparency false

theorem coefficient (p q r : Index) : polarization (E p) (E q) (E r)=BundleCubicWeights.coeff p q r := by
  have one (k : Index) : traceOne k.1=BundleCubicWeights.f1 k := by
    unfold traceOne BundleCubicWeights.f1 BundleCubicWeights.z1 BundleCubicWeights.a BundleCubicWeights.b;simp [Prod.ext_iff,apply_ite]
  have two (k l : Index) : traceTwo k.1 l.1=BundleCubicWeights.f2 k l := by
    simp [traceTwo,traceOne,BundleCubicWeights.f2,BundleCubicWeights.a,BundleCubicWeights.b,Prod.ext_iff,mul_ite,mul_comm]
  have three (k l m : Index) : traceThree k.1 l.1 m.1=BundleCubicWeights.f3 k l m := by
    simp [traceThree,traceOne,BundleCubicWeights.f3,BundleCubicWeights.a,BundleCubicWeights.b,Prod.ext_iff,mul_ite,mul_comm]
  have cross (p q r : Index) : ordered p q r=BundleCubicWeights.cx p q r := by rw [ordered,BundleCubicWeights.cx,three];rfl
  rw [physical_coefficient,BundleCubicWeights.coeff]
  simp only [cross,dtrace,BundleCubicWeights.cd,one,two,three,BundleCubicWeights.slotSum,BundleCubicWeights.t,Int.cast_ite,Int.cast_ofNat,Int.cast_zero]

abbrev genX := BundleCubicWeights.X
abbrev genY := BundleCubicWeights.Y
abbrev factor (p : Cube) := BundleCubicWeights.factorAt (p 0) (p 1)

theorem cubic_preserved (p : Cube) (v : Index→ℂ) :
    invariant (synth (diagPath genX genY p *ᵥ v))=invariant (synth v) := by
  apply mul_left_cancel₀ (by norm_num : (6:ℂ)≠0)
  rw [cubic_expansion,cubic_expansion]
  apply Finset.sum_congr rfl;intro a _
  apply Finset.sum_congr rfl;intro b _
  apply Finset.sum_congr rfl;intro c _
  simp only [coefficient,diagPath,Matrix.diagonal_mulVec_single,Matrix.mulVec_diagonal]
  change (factor p a*v a)*(factor p b*v b)*(factor p c*v c)*_=_
  by_cases hc : BundleCubicWeights.coeff a b c=0
  · simp [hc]
  · have h:=BundleCubicWeights.cubic_phase a b c hc (p 0) (p 1)
    change factor p a*factor p b*factor p c=1 at h
    linear_combination (v a*v b*v c*BundleCubicWeights.coeff a b c)*h

theorem unitary (p : Cube) : diagPath genX genY p∈Matrix.unitaryGroup Index ℂ := by
  rw [Matrix.mem_unitaryGroup_iff,Matrix.star_eq_conjTranspose,diagPath,diagonal_conjTranspose,diagonal_mul_diagonal,←diagonal_one]
  congr 1;funext k
  change factor p k*(starRingEnd ℂ) (factor p k)=1
  rw [Complex.mul_conj',BundleCubicWeights.factor_unit];norm_num

theorem face_exponentials : (∀k : Index,edgeVector genX genY 0 k=χ k.1.1) ∧
    (∀k : Index,edgeVector genX genY 1 k=χ (-k.1.2)) ∧
    (∀k : Index,edgeVector genX genY 2 k=1) :=
  ⟨fun k=>(BundleCubicWeights.edge_phases k).1,fun k=>(BundleCubicWeights.edge_phases k).2,fun _=>rfl⟩

/-- The unitary stabilizer of the tri-matrix cubic in Weyl--Fourier coordinates. -/
def stabilizer : Subgroup (Matrix.unitaryGroup Index ℂ) where
  carrier := {g | ∀v : Index→ℂ,invariant (synth (g.val *ᵥ v))=invariant (synth v)}
  one_mem' := fun v=>by simp
  mul_mem' {g h} hg hh v := by
    change invariant (synth ((g.val*h.val) *ᵥ v))=_
    rw [←Matrix.mulVec_mulVec,hg,hh]
  inv_mem' {g} hg v := by
    have h := hg ((g⁻¹).val *ᵥ v)
    change invariant (synth (g.val *ᵥ ((g⁻¹).val *ᵥ v)))=_ at h
    rw [Matrix.mulVec_mulVec] at h
    have eq : g.val*(g⁻¹).val=1 := congrArg Subtype.val (mul_inv_cancel g)
    rw [eq,Matrix.one_mulVec] at h
    exact h.symm

def compensator (p : Cube) : stabilizer :=
  ⟨⟨diagPath genX genY p,unitary p⟩,cubic_preserved p⟩

/-- An explicit path to the identity inside the compact cubic stabilizer. -/
theorem in_identity_component (p : Cube) :
    ∃ c : ℝ→stabilizer, Continuous c ∧ c 0=1 ∧ c 1=compensator p := by
  refine ⟨fun t=>compensator (t • p),?_,?_,?_⟩
  · apply Continuous.subtype_mk
    apply Continuous.subtype_mk
    apply continuous_pi;intro a;apply continuous_pi;intro b
    exact ((diagPath_reg genX genY 1 a b).continuous).comp (continuous_id.smul continuous_const)
  · apply Subtype.ext;apply Subtype.ext
    change diagPath genX genY (0 • p)=1
    simp [diagPath,phase]
  · change compensator ((1:ℝ) • p)=compensator p
    rw [one_smul]

end OM5.BundleFrame.Exceptional
