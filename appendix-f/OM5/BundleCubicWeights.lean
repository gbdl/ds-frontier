module
public import OM5.BundleFrameWeyl

/-! Exact lift of the two inverse face characters to commuting phases
in the 27-dimensional cubic model. Work in integer pairs representing
a+bζ when certifying the support of the polarized cubic. -/
@[expose] public section
namespace OM5.BundleCubicWeights
open BundleFrame.Weyl PhysicalWall
abbrev K := (Fin 3 × Fin 3) × Fin 3
abbrev P := ℤ×ℤ
def a (p : K) := p.1.1
def b (p : K) := p.1.2
def t (p : K) := p.2
def ph (z : Fin 3) : P := ![(1,0),(0,1),(-1,-1)] z
noncomputable def ev : P→+ℂ where
  toFun v := v.1+v.2*zeta
  map_zero' := by simp
  map_add' x y := by simp;ring
theorem ev_ph (z : Fin 3) : ev (ph z)=χ z := by
  have h := BundleHolonomy.zeta_root.geom_sum_eq_zero (by decide)
  rw [Finset.sum_range_succ,Finset.sum_range_succ,Finset.sum_range_one] at h
  fin_cases z <;> simp [ev,ph,χ] <;> linear_combination -h

def z1 (p : K) : ℤ := if a p=0 ∧ b p=0 then 3 else 0
def z2 (p q : K) : P :=
  if a p+a q=0 ∧ b p+b q=0 then (3:ℤ) • ph (b p*a q) else 0
def z3 (offset : Fin 3) (p q r : K) : P :=
  if a p+a q+a r=0 ∧ b p+b q+b r=0 then
    (3:ℤ) • ph (offset+b p*a q+(b p+b q)*a r) else 0
def slotSum (p q r : K) : ℤ := if t p+t q+t r=0 then 3 else 0

def detTerm (p q r : K) : P :=
  (z1 p*z1 q*z1 r,0)-z1 p • z2 q r-z1 q • z2 p r-z1 r • z2 p q+
    z3 0 p q r+z3 0 p r q

def crossTerm (p q r : K) := z3 (t q+2*t r) p q r
def integralCoeff (p q r : K) := slotSum p q r • detTerm p q r -
  (crossTerm p q r+crossTerm p r q+crossTerm q p r+crossTerm q r p+crossTerm r p q+crossTerm r q p)

noncomputable def f1 (p : K) : ℂ := z1 p
noncomputable def f2 (p q : K) : ℂ :=
  if a p+a q=0 ∧ b p+b q=0 then 3*χ (b p*a q) else 0
noncomputable def f3 (p q r : K) : ℂ :=
  if a p+a q+a r=0 ∧ b p+b q+b r=0 then 3*χ (b p*a q+(b p+b q)*a r) else 0
noncomputable def cd (p q r : K) :=
  f1 p*f1 q*f1 r-f1 p*f2 q r-f1 q*f2 p r-f1 r*f2 p q+f3 p q r+f3 p r q
noncomputable def cx (p q r : K) := χ (t q+2*t r)*f3 p q r
noncomputable def coeff (p q r : K) : ℂ := (slotSum p q r:ℂ)*cd p q r-
  (cx p q r+cx p r q+cx q p r+cx q r p+cx r p q+cx r q p)

theorem ev_scale (n : ℤ) (v : P) : ev (n • v)=(n:ℂ)*ev v :=
  (ev.map_zsmul n v).trans (zsmul_eq_mul ..)

theorem ev_z2 (p q : K) : ev (z2 p q)=f2 p q := by
  unfold z2 f2; split <;> simp only [ev_scale,ev_ph,map_zero,Int.cast_ofNat]
theorem ev_z3 (s : Fin 3) (p q r : K) : ev (z3 s p q r)=χ s*f3 p q r := by
  unfold z3 f3; split <;> simp only [ev_scale,ev_ph,map_zero,Int.cast_ofNat,character_add,mul_zero] <;> ring
theorem ev_det (p q r : K) : ev (detTerm p q r)=cd p q r := by
  simp only [detTerm,cd,ev_z2,ev_z3,map_sub,map_add,ev_scale,f1]
  simp [ev,χ]
theorem ev_coeff (p q r : K) : ev (integralCoeff p q r)=coeff p q r := by
  simp only [integralCoeff,coeff,crossTerm,cx,ev_z3,map_sub,map_add,ev_scale,ev_det]

def wx (p : K) : ℤ := (![![![0,0,0],![0,0,0],![0,0,0]],![![-1,-1,2],![-1,2,-1],![2,-1,-1]],![![1,1,-2],![-2,1,1],![1,-2,1]]] : Fin 3→Fin 3→Fin 3→ℤ) (a p) (b p) (t p)
def wy (p : K) : ℤ := (![![![0,0,0],![1,-2,1],![-1,2,-1]],![![0,0,0],![1,1,-2],![2,-1,-1]],![![0,0,0],![-2,1,1],![-1,-1,2]]] : Fin 3→Fin 3→Fin 3→ℤ) (a p) (b p) (t p)

theorem endpoints : ∀p : K, (Fin.intCast (wx p):Fin 3)= -a p ∧ (Fin.intCast (wy p):Fin 3)=b p := by decide +kernel

set_option maxRecDepth 40000 in
set_option maxHeartbeats 8000000 in
/-- Only the support is tested. All 27³ coefficient computations use
the relation 1+ζ+ζ²=0 in integer arithmetic. Fix the first index
to let the kernel check each block of 27² triples separately. -/
theorem integral_support : ∀p q r : K,
    wx p+wx q+wx r=0 ∧ wy p+wy q+wy r=0 ∨ integralCoeff p q r=0 := by
  rintro ⟨⟨i,j⟩,k⟩
  fin_cases i <;> fin_cases j <;> fin_cases k <;> decide +kernel

theorem support (p q r : K) (h : coeff p q r≠0) :
    wx p+wx q+wx r=0 ∧ wy p+wy q+wy r=0 := by
  rcases integral_support p q r with ok|no
  · exact ok
  · exact False.elim (h (by rw [←ev_coeff,no,map_zero]))

end OM5.BundleCubicWeights
