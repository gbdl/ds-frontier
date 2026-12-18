module
public import OM5.BundleCubicWeights

/-! Continuous commuting lifts of the face phases. The factors multiplying
each nonzero monomial of the polarized cubic have product one. -/
@[expose] public noncomputable section
namespace OM5.BundleCubicWeights
open BundleProjector BundleFrame BundleFrame.Weyl PhysicalWall Matrix

def X (p : K) : ℂ := iu*(wx p:ℂ)
def Y (p : K) : ℂ := iu*(wy p:ℂ)

theorem residues : ∀p : K, -wx p=((a p).val:ℤ)+3*((-wx p)/3) ∧
    -wy p=((-(b p)).val:ℤ)+3*((-wy p)/3) := by decide +kernel

theorem lifted_endpoint (z : ℤ) (k : Fin 3) (j : ℤ)
    (h : -z=(k.val:ℤ)+3*j) : phase (-(iu*(z:ℂ))) 1=χ k := by
  have p : Complex.exp iu=zeta := by unfold iu κ zeta; congr 1;ring
  have shift : zeta^((3:ℤ)*j)=1 := by rw [zpow_mul,show zeta^(3:ℤ)=1 by exact_mod_cast BundleHolonomy.zeta_root.pow_eq_one,one_zpow]
  have eig : zeta^((k.val:ℤ))=χ k := by fin_cases k <;> norm_num [χ]
  simp only [phase,Complex.ofReal_one,mul_one]
  rw [show -(iu*(z:ℂ))=((-z:ℤ):ℂ)*iu by push_cast;ring,Complex.exp_int_mul,p,h,
    zpow_add₀ (by simp [zeta]),shift,mul_one,eig]

theorem edge_phases (p : K) :
    phase (-(X p)) 1=χ (a p) ∧ phase (-(Y p)) 1=χ (-(b p)) :=
  ⟨lifted_endpoint _ _ _ (residues p).1,lifted_endpoint _ _ _ (residues p).2⟩

theorem edge_matrices : diagonal (edgeVector X Y 0)=diagonal (fun p=>χ (a p)) ∧
    diagonal (edgeVector X Y 1)=diagonal (fun p=>χ (-(b p))) ∧
    diagonal (edgeVector X Y 2)=(1:Mat K) := by
  simp [edgeVector,(edge_phases _).1,(edge_phases _).2,diagonal_one]

def factorAt (u v : ℝ) (p : K) : ℂ := phase (X p) u*phase (Y p) v

theorem cubic_phase (p q r : K) (h : coeff p q r≠0) (u v : ℝ) :
    factorAt u v p*factorAt u v q*factorAt u v r=1 := by
  obtain ⟨x,y⟩ := support p q r h
  have cx : (wx p:ℂ)+(wx q:ℂ)+(wx r:ℂ)=0 := by exact_mod_cast x
  have cy : (wy p:ℂ)+(wy q:ℂ)+(wy r:ℂ)=0 := by exact_mod_cast y
  simp only [factorAt,phase,←Complex.exp_add]
  rw [show X p*(u:ℂ)+Y p*(v:ℂ)+(X q*(u:ℂ)+Y q*(v:ℂ))+(X r*(u:ℂ)+Y r*(v:ℂ))=0 by
    unfold X Y;linear_combination iu*(u:ℂ)*cx+iu*(v:ℂ)*cy,Complex.exp_zero]

theorem factor_unit (u v : ℝ) (p : K) : ‖factorAt u v p‖=1 := by
  simp [factorAt,phase,X,Y,iu,κ,Complex.norm_exp,Complex.mul_re,Complex.mul_im]

end OM5.BundleCubicWeights
