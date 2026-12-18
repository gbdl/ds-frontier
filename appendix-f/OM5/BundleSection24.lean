module
public import OM5.BundleChernLevel
public import OM5.BundleAdjoint
public import OM5.BundleAtlas
public import OM5.BundleDiscrete
public import OM5.BundleMagnetic
public import OM5.BundleCycle
public import OM5.BundleGaugeCS
public import OM5.BundleFrameLevelConjugacy
public import OM5.BundleFrameBlockPeriod
public import OM5.BundleMappingExplicitCylinder
public import OM5.BundleFluxCollapseDegree
public import OM5.BundleFluxSphere
public import OM5.BundleFluxCocycle
public import OM5.BundleFluxGravityFrame
public import OM5.BundleFluxGravitySpin
public import OM5.BundleFluxGravityCaps
public import OM5.BundleFluxSource
public import OM5.BundleGaugeSmooth
public import OM5.BundleCanonicalPhysical
public import OM5.BundleRelativeRegular

/-! The §2.4 calculation with explicit period representatives, and the
separate comparison theorem for a differential character and a flat
class obeying the geometric restriction laws. -/
@[expose] public noncomputable section
namespace OM5.BundleSection24
open MeasureTheory
open BundleMapping (Turns)
open BundleFlux (Components TransverseField)

theorem period_iff (a b : ℝ) : (a:Turns)=(b:Turns) ↔ PhysicalWall.samePeriod a b := by
  constructor
  · intro h
    have d : ((a-b:ℝ):Turns)=0 := by rw [AddCircle.coe_sub,h,sub_self]
    obtain ⟨n,e⟩ := (AddCircle.coe_eq_zero_iff 1).mp d
    simp only [zsmul_eq_mul,mul_one] at e
    exact ⟨n,by linarith⟩
  · rintro ⟨n,rfl⟩
    have e : ((n:ℝ):Turns)=0 := (AddCircle.coe_eq_zero_iff 1).mpr ⟨n,by simp⟩
    rw [AddCircle.coe_add,e,add_zero]

def bulk (small : Bool) (c p : ℝ) (other : Components) (Y : TransverseField) : ℝ :=
  if small then BundleFlux.smallIntegral (BundleFlux.density c p other Y (1/4) (1/4))
  else BundleFlux.genericIntegral (BundleFlux.density c p other Y 0 0)

/-- The first sweep by itself fixes the coefficient modulo four. -/
theorem generic_test (p : ℝ) (other : Components) (Y : TransverseField) :
    (bulk false (-8) p other Y : Turns)=BundleMapping.torusCycle (BundleMapping.explicitClass 1) ↔
      ∃m : ℤ, p=20/3+4*m := by
  rw [BundleMapping.explicit_generic, period_iff]
  change PhysicalWall.samePeriod (BundleFlux.genericIntegral _) _ ↔ _
  rw [(BundleFlux.integrals (-8) p other Y 0 0).1]
  constructor <;> rintro ⟨m, h⟩ <;> exact ⟨m, by linarith⟩

/-- The paper's m₃=0 four-form, evaluated on any four ambient vectors.
The third row on the right is the covector f₄ − (5/6)ds. -/
theorem reference_pair (r : ModeInventory.Seven) (v : Fin 4 → ModeInventory.Seven) :
    let rows := fun h => Matrix.of (fun i j => ModeInventory.coframe r (v j)
      (BundleFlux.indices true true h i))
    (-8)*BundleFlux.blade true true false r v + (20/3)*BundleFlux.blade true true true r v =
      (-8)*((rows false).updateRow 2
        ((rows false) 2 + (-(5/6:ℝ)) • (rows true) 2)).det := by
  intro rows
  have replaceRow : (rows false).updateRow 2 ((rows true) 2) = rows true := by
    ext i j
    fin_cases i <;> simp [rows, Matrix.updateRow, BundleFlux.indices, Function.update]
  change (-8)*(rows false).det + (20/3)*(rows true).det = _
  rw [Matrix.det_updateRow_add, Matrix.updateRow_eq_self, Matrix.det_updateRow_smul, replaceRow]
  ring

theorem periods :
    BundleFilling.fillingIntegral BundleFilling.taper= -1/3 ∧
    BundleMapping.torusCycle (BundleMapping.explicitClass 1)=
      ((BundleFilling.fillingIntegral BundleFilling.taper):Turns) ∧
    BundleMapping.chain (BundleMapping.explicitClass 1)=((-1/6:ℝ):Turns) ∧
    BundleMapping.chain (BundleMapping.explicitClass 0)=((1/3:ℝ):Turns) := by
  rw [BundleFilling.filled_value]
  exact ⟨rfl,by simpa only [neg_div] using BundleMapping.explicit_generic 1,by simpa only [neg_div] using BundleMapping.explicit_branches.2,
    BundleMapping.explicit_branches.1⟩

/-- Neither of the numerical wall periods occurs among the inputs. -/
theorem flux_iff (p : ℝ) (other : Components) (Y : TransverseField) :
    ((bulk false (-8) p other Y:Turns)=BundleMapping.torusCycle (BundleMapping.explicitClass 1) ∧
     (bulk true (-8) p other Y:Turns)=BundleMapping.chain (BundleMapping.explicitClass 1)) ↔
      ∃ m : ℤ,p=20/3+8*m := by
  rw [BundleMapping.explicit_generic,BundleMapping.explicit_branches.2,period_iff,period_iff]
  simpa only [neg_div,bulk,ite_false,ite_true,Bool.false_eq_true] using BundleFlux.tests p other Y

theorem alternate_flux (p : ℝ) (other : Components) (Y : TransverseField) :
    ((bulk false (-8) p other Y:Turns)=BundleMapping.torusCycle (BundleMapping.explicitClass 0) ∧
     (bulk true (-8) p other Y:Turns)=BundleMapping.chain (BundleMapping.explicitClass 0)) ↔
      ∃ m : ℤ,p=32/3+8*m := by
  rw [BundleMapping.explicit_generic,BundleMapping.explicit_branches.1,period_iff,period_iff]
  change (PhysicalWall.samePeriod (BundleFlux.genericIntegral _) _ ∧ PhysicalWall.samePeriod (BundleFlux.smallIntegral _) _) ↔ _
  rw [(BundleFlux.integrals (-8) p other Y 0 0).1,(BundleFlux.integrals (-8) p other Y 0 0).2]
  constructor
  · rintro ⟨_,m,e⟩;exact ⟨m,by linarith⟩
  · rintro ⟨m,rfl⟩;exact ⟨⟨2*m+1,by push_cast;ring⟩,⟨m,by ring⟩⟩

/-- Gauge-fixed Hermitian CS, determinant/Bockstein periods, and both
flux measurements in one theorem. All connection and cochain inputs are
the stated explicit bundle data. -/
theorem concrete_wall (y p : ℝ) (other : Components) (Y : TransverseField) :
    BundleFrame.integral BundleGaugeCS.density= -(1/3:ℂ) ∧
    BundleMapping.torusCycle (BundleMapping.chernEvaluation 1 y)=(↑(-(1/3:ℝ)):Turns) ∧
    BundleMapping.chain (BundleMapping.chernEvaluation 1 y)=(↑(-(1/6:ℝ)):Turns) ∧
    (((bulk false (-8) p other Y:Turns)=BundleMapping.torusCycle (BundleMapping.chernEvaluation 1 y) ∧
      (bulk true (-8) p other Y:Turns)=BundleMapping.chain (BundleMapping.chernEvaluation 1 y)) ↔
      ∃m:ℤ,p=20/3+8*m) := by
  have g := (BundleMapping.chern_evaluations 1 y).2
  have h := BundleMapping.fixed_chern_period y
  refine ⟨BundleGaugeCS.cubic_model,g,h,?_⟩
  rw [g,h,←BundleMapping.explicit_generic 1,←BundleMapping.explicit_branches.2]
  exact flux_iff p other Y

/-- A comparison theorem without a numerical phase as a hypothesis.
An integral of the given curvature, a generic comparison between two
models of the same character, and a pullback of cocycles on the 3u cover
are the geometric inputs. The last comparison is up to a coboundary. -/
theorem physical_comparison
    {I : BundleCycle.Cell 4→ℝ} (H : BundleCycle.Character I)
    (curvature : I BundleCycle.disk=BundleFilling.fillingIntegral BundleFilling.taper)
    (C : BundleMapping.Deck→BundleMapping.Deck→BundleMapping.Deck→Turns)
    (closed : ∀g h k l,BundleMapping.cob3 C g h k l=0) (norm : BundleMapping.normalized C)
    (compareGeneric : BundleMapping.torusCycle C=H.eval (BundleCycle.radialCycle 1))
    (F : (Fin 3→BundleHolonomy.M)→(Fin 3→BundleHolonomy.M)→(Fin 3→BundleHolonomy.M)→Turns)
    (fnorm : BundleMapping.normalized F)
    (t : Fin 3→ℝ) (D : BundleMapping.Deck→BundleMapping.Deck→Turns)
    (restrictC : ∀g h k,C (BundleMapping.tripleU g) (BundleMapping.tripleU h) (BundleMapping.tripleU k)=
      BundleMapping.flatLines 1 t g h k+
      F (BundleMapping.coveredBlocks g) (BundleMapping.coveredBlocks h) (BundleMapping.coveredBlocks k)+
      BundleMapping.d2 D g h k) :
    BundleMapping.torusCycle C=((-1/3:ℝ):Turns) ∧ BundleMapping.chain C=((-1/6:ℝ):Turns) ∧
    ∀p other Y, ((bulk false (-8) p other Y:Turns)=BundleMapping.torusCycle C ∧
      (bulk true (-8) p other Y:Turns)=BundleMapping.chain C) ↔ ∃m:ℤ,p=20/3+8*m := by
  have hg : BundleMapping.torusCycle C= (↑(-(1/3:ℝ)):Turns) := by
    simpa only [neg_div] using compareGeneric.trans (BundleCycle.boundary_value H curvature)
  have hs := (BundleMapping.branches (h:=BundleMapping.chain C) hg).2.mp
    (by simpa only [Int.cast_one] using BundleMapping.period_from_covered_blocks C closed norm F fnorm 1 t D restrictC)
  simp only [neg_div] at *
  refine ⟨hg,hs,fun p other Y=>?_⟩
  rw [hg,hs,←BundleMapping.explicit_generic 1,←BundleMapping.explicit_branches.2]
  exact flux_iff p other Y


/-- Transgression of the integral mixed lifting obstruction minus the
magnetic second Chern class. Its two periods, the flux equivalence, and
the winding of every displayed large gauge are computed without any
character-comparison hypothesis. -/
theorem integral_wall (p : ℝ) (other : Components) (Y : TransverseField) (n : ℤ) :
    let T := fun g h k : BundleMapping.Deck =>
      BundleCanonical.transgress (BundleCanonical.chernLevel (-1))
        (BundleCanonical.proj g) (BundleCanonical.proj h) (BundleCanonical.proj k)
    BundleMapping.torusCycle T=(↑(-(1/3:ℝ)):Turns) ∧
    BundleMapping.chain T=(↑(-(1/6:ℝ)):Turns) ∧
    (((bulk false (-8) p other Y:Turns)=BundleMapping.torusCycle T ∧
      (bulk true (-8) p other Y:Turns)=BundleMapping.chain T) ↔ ∃m:ℤ,p=20/3+8*m) ∧
    BundleFrame.integral (BundleGaugeChange.hermitian
      (BundleGaugeCS.compose (BundleGaugeChange.large n) BundleGaugeCS.V))= -(1/3:ℂ)-n := by
  intro T
  have ⟨g,s⟩ := BundleCanonical.chern_periods (-1)
  change BundleMapping.torusCycle T=_ at g
  change BundleMapping.chain T= _ at s
  have small : BundleMapping.chain T=(↑(-(1/6:ℝ)):Turns) := by
    convert s using 2;norm_num
  refine ⟨g,small,?_,?_⟩
  · rw [g,small,←BundleMapping.explicit_generic 1,←BundleMapping.explicit_branches.2]
    exact flux_iff p other Y
  · rw [BundleGaugeChange.ordinary_form];exact (BundleGaugeChange.all_windings n).2.2

/-- Starting at any admissible cochain background, the explicit integer
translation realizes the two changes of measured flux for every m₃,
preserving the specified source, shift and obstruction cochains. -/
theorem relative_sector (B : BundleRelative.DifferentialData) {o shift source}
    (desc : BundleRelative.Descends B) (eqs : BundleRelative.HasDefects B o shift source)
    (m k : ℤ) (other : Components) (Y : TransverseField) :
    let p (m : ℤ) : ℝ := 20/3+8*m
    let c := BundleRelative.sweepChain false 0 0
    let s := BundleRelative.sweepChain true (1/4) (1/4)
    let B' := BundleRelative.translate k B
    BundleRelative.Descends B' ∧ BundleRelative.HasDefects B' o shift source ∧
    BundleRelative.translate (-k) B'=B ∧
    bulk false (-8) (p (m+k)) other Y-bulk false (-8) (p m) other Y =
      ((BundleRelative.pair B' c-BundleRelative.pair B c:ℤ):ℝ) ∧
    bulk true (-8) (p (m+k)) other Y-bulk true (-8) (p m) other Y =
      ((BundleRelative.pair B' s-BundleRelative.pair B s:ℤ):ℝ) := by
  intro p c s B'
  obtain ⟨hd,hb,inv,_,_,g,h⟩ := BundleRelative.relative_flux_action k B desc eqs
  refine ⟨hd,hb,inv,?_,?_⟩
  · change BundleFlux.genericIntegral _-BundleFlux.genericIntegral _=_
    rw [(BundleFlux.integrals (-8) (p (m+k)) other Y 0 0).1,(BundleFlux.integrals (-8) (p m) other Y 0 0).1]
    change _=((BundleRelative.pair (BundleRelative.translate k B) _-BundleRelative.pair B _:ℤ):ℝ)
    rw [g];dsimp only [p];push_cast;ring
  · change BundleFlux.smallIntegral _-BundleFlux.smallIntegral _=_
    rw [(BundleFlux.integrals (-8) (p (m+k)) other Y 0 0).2,(BundleFlux.integrals (-8) (p m) other Y 0 0).2]
    change _=((BundleRelative.pair (BundleRelative.translate k B) _-BundleRelative.pair B _:ℤ):ℝ)
    rw [h];dsimp only [p];push_cast;ring

end OM5.BundleSection24
