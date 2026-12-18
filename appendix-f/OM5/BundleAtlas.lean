module
public import OM5.BundleHolonomy
public import Mathlib.Topology.FiberBundle.Basic
public import Mathlib.Topology.Algebra.Group.Quotient
public import Mathlib.Analysis.Matrix.Normed
public import Mathlib.Analysis.Complex.Basic

/-! The two commuting face identifications define a topological bundle
over T² × ℂ. Its restriction to |z| ≤ 1 is the bundle for the disk
interpolation. Chart changes are left translations and preserve the
principal right action. -/
@[expose] public noncomputable section
namespace OM5.BundleAtlas
open Set BundleHolonomy
abbrev Base := UnitAddCircle × UnitAddCircle × ℂ
abbrev Charts := ℝ × ℝ

local instance : IsTopologicalGroup SU where
  continuous_mul := (continuous_subtype_val.comp continuous_fst).mul
    (continuous_subtype_val.comp continuous_snd) |>.subtype_mk _
  continuous_inv := (continuous_subtype_val.star).subtype_mk _

def lift (a : ℝ) (x : UnitAddCircle) : ℝ := AddCircle.equivIco 1 a x
theorem integer_overlap (i j : ℝ) (x : UnitAddCircle) : ∃n:ℤ,(n:ℝ)=lift j x-lift i x := by
  have e : ((lift j x-lift i x:ℝ):UnitAddCircle)=0 := by
    simp only [lift,AddCircle.coe_sub,AddCircle.coe_equivIco,sub_self]
  simpa only [zsmul_eq_mul,mul_one] using (AddCircle.coe_eq_zero_iff (1:ℝ)).mp e

def jump (i j : ℝ) (x : UnitAddCircle) : ℤ := (integer_overlap i j x).choose
theorem jump_eq (i j : ℝ) (x : UnitAddCircle) : ((jump i j x):ℝ)=lift j x-lift i x :=
  (integer_overlap i j x).choose_spec

theorem jump_self (i : ℝ) (x : UnitAddCircle) : jump i i x=0 := by
  exact_mod_cast (jump_eq i i x).trans (sub_self _)
theorem jump_add (i j k : ℝ) (x : UnitAddCircle) : jump j k x+jump i j x=jump i k x := by
  exact_mod_cast (show (jump j k x:ℝ)+(jump i j x:ℝ)=(jump i k x:ℝ) by simp only [jump_eq];ring)
theorem jump_cont (i j : ℝ) (x : UnitAddCircle) (hi : x≠(i:UnitAddCircle)) (hj : x≠(j:UnitAddCircle)) :
    ContinuousAt (jump i j) x := by
  apply Int.isClosedEmbedding_coe_real.isEmbedding.isInducing.continuousAt_iff.mpr
  change ContinuousAt (fun y=>(jump i j y:ℝ)) x
  simp only [jump_eq]
  exact (continuousAt_subtype_val.comp (AddCircle.continuousAt_equivIco 1 j hj)).sub
    (continuousAt_subtype_val.comp (AddCircle.continuousAt_equivIco 1 i hi))

def word (u v : ℤ) : H := (mapH du)^u*(mapH sv)^v
theorem word_add (u v m n : ℤ) : word (u+m) (v+n)=word u v*word m n := by
  simp only [word,zpow_add,mul_assoc]
  rw [←mul_assoc ((mapH du)^m), (commuting_triple.1.zpow_zpow m v).eq,mul_assoc]

def change (i j : Charts) (x : Base) (h : H) :=
  word (jump i.1 j.1 x.1) (jump i.2 j.2 x.2.1)*h

def chart (i : Charts) : Set Base := {x| x.1 ≠ (i.1:UnitAddCircle) ∧ x.2.1 ≠ (i.2:UnitAddCircle)}

def cut (x : UnitAddCircle) : ℝ := if x=0 then 1/2 else 0
theorem avoids (x : UnitAddCircle) : x≠(cut x:UnitAddCircle) := by
  by_cases hx : x=0
  · rw [cut,if_pos hx,hx]
    intro h
    obtain ⟨n,hn⟩ := (AddCircle.coe_eq_zero_iff (1:ℝ)).mp h.symm
    simp only [zsmul_eq_mul,mul_one] at hn
    have l : 0<n := by exact_mod_cast (show (0:ℝ)<n by linarith)
    have r : n<1 := by exact_mod_cast (show (n:ℝ)<1 by linarith)
    omega
  · simpa [cut,hx] using hx

set_option maxHeartbeats 800000 in
/-- The transition functions are defined on genuine open subsets of the
quotient base. They obey the Čech cocycle identity there. -/
def core : FiberBundleCore Charts Base H where
  baseSet := chart
  isOpen_baseSet i := (isOpen_ne_fun continuous_fst continuous_const).inter
    (isOpen_ne_fun (continuous_fst.comp continuous_snd) continuous_const)
  indexAt x := (cut x.1,cut x.2.1)
  mem_baseSet_at x := ⟨avoids _,avoids _⟩
  coordChange := change
  coordChange_self i x _ h := by simp [change,jump_self,word]
  coordChange_comp i j k x _ h := by
    simp only [change,←mul_assoc,←word_add,jump_add]
  continuousOn_coordChange i j := by
    rintro ⟨x,h⟩ ⟨⟨hi,hj⟩,_⟩
    have a := jump_cont i.1 j.1 x.1 hi.1 hj.1
    have b := jump_cont i.2 j.2 x.2.1 hi.2 hj.2
    have w : Continuous (fun q : ℤ×ℤ=>word q.1 q.2) := continuous_of_discreteTopology
    have h₁ : ContinuousAt (fun p : Base×H=>p.1.1) (x,h) := (continuous_fst.comp continuous_fst).continuousAt
    have h₂ : ContinuousAt (fun p : Base×H=>p.1.2.1) (x,h) :=
      (continuous_fst.comp (continuous_snd.comp continuous_fst)).continuousAt
    have z := (w.continuousAt.comp ((a.comp (f:=fun p : Base×H=>p.1.1) h₁).prodMk (b.comp (f:=fun p : Base×H=>p.1.2.1) h₂))).mul
      (continuous_snd.continuousAt (x:=(x,h)))
    exact z.continuousWithinAt

theorem principal (i j : Charts) (x : Base) (a b : H) :
    core.coordChange i j x (a*b)=core.coordChange i j x a*b := (mul_assoc ..).symm

theorem generators : word 1 0=mapH du ∧ word 0 1=mapH sv := by simp [word]

end OM5.BundleAtlas
