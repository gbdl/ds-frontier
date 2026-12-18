module
public import OM5.BundleProjectorIntegral
public import Mathlib.LinearAlgebra.UnitaryGroup

/-! Special-unitary membership, the rank-one projector, and the clock,
shift and central face maps of the smooth cubical transport. -/
@[expose] public noncomputable section
namespace OM5.BundleProjector
open Matrix PhysicalWall
open scoped Matrix ComplexConjugate
set_option backward.isDefEq.respectTransparency false

private theorem iu_conj : star iu= -iu := by
  simp [iu,κ,Complex.star_def]

private theorem phase_star (b : ℂ) (u : ℝ) : star (phase b u)=phase (star b) u := by
  simp only [phase,Complex.star_def,←Complex.exp_conj,map_mul,Complex.conj_ofReal]

private theorem frame_star (u v : ℝ) : (frame u v)ᴴ=inverseFrame u v := by
  rw [frame,inverseFrame,conjTranspose_mul]
  have yy : (Y iu u)ᴴ=Y (-iu) u := by
    ext i j;fin_cases i <;> fin_cases j <;> simp [Y,conjTranspose_apply,diagonal_apply,phase_star,iu_conj]
  rw [yy]
  congr 1
  ext i j;fin_cases i <;> fin_cases j <;> simp [R,Ri,rot,conjTranspose_apply,-Complex.ofReal_sin,-Complex.ofReal_cos]

private theorem spectrum_star (σ : ℝ) : (spectrum iu σ)ᴴ=spectrum (-iu) σ := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [spectrum,conjTranspose_apply,diagonal_apply,phase_star,iu_conj]

theorem transport_star (u v σ : ℝ) : (U u v σ)ᴴ=Ui u v σ := by
  simp only [U,Ui,conjBy,conjTranspose_mul,←frame_star,conjTranspose_conjTranspose,spectrum_star,mul_assoc]

theorem wallU_adjoint (u v σ : ℝ) : (wallU u v σ)⁻¹=(wallU u v σ)ᴴ :=
  (wallU_inverse ..).trans (transport_star ..).symm

theorem special_unitary (u v σ : ℝ) : wallU u v σ ∈ Matrix.specialUnitaryGroup (Fin 3) ℂ := by
  rw [Matrix.mem_specialUnitaryGroup_iff,Matrix.mem_unitaryGroup_iff',Matrix.star_eq_conjTranspose,wallU,transport_star]
  refine ⟨(transport_inverse ..).1,?_⟩
  have sf : (spectrum iu σ).det=1 := by
    simp only [spectrum,det_diagonal,Fin.prod_univ_succ,Matrix.cons_val_zero,Matrix.cons_val_succ,Matrix.cons_val_fin_one,
      Finset.univ_unique,Finset.prod_singleton,mul_one]
    simp [phase,←Complex.exp_add,←add_mul]; convert Complex.exp_zero using 2; ring
  have fr := congrArg det (frame_inverse u (turn v)).1
  simpa [U,conjBy,det_mul,sf] using! fr

def basisProj : M := diagonal ![1,0,0]
def n (u v : ℝ) : Fin 3→ℂ := ![Real.cos v,phase iu u*(Real.sin v),0]
def proj (u v : ℝ) := conjBy (frame u v) (inverseFrame u v) basisProj

theorem projector_entries (u v : ℝ) (i j : Fin 3) :
    proj u v i j=n u v i*star (n u v j) := by
  fin_cases i <;> fin_cases j <;>
    simp [proj,conjBy,frame,inverseFrame,Y,R,Ri,rot,basisProj,n,Matrix.mul_apply,
      Fin.sum_univ_succ,diagonal_apply,Matrix.vecMul_diagonal,phase_star,iu_conj,-Complex.ofReal_sin,-Complex.ofReal_cos] <;> ring <;> simp

theorem projector_identities (u v : ℝ) : proj u v*proj u v=proj u v ∧ (proj u v)ᴴ=proj u v ∧ (proj u v).trace=1 := by
  have id : basisProj*basisProj=basisProj := by simp only [basisProj,diagonal_mul_diagonal];congr 1;funext i;fin_cases i <;> simp
  refine ⟨by rw [proj,conjBy_mul (frame_inverse u v).2,id],?_,?_⟩
  · ext i j; simp [conjTranspose_apply,projector_entries,mul_comm]
  · rw [proj,conjBy_trace (frame_inverse u v).2]
    simp [basisProj,Matrix.trace,Fin.sum_univ_succ]

private theorem phase_shift : phase iu 1=zeta ∧ phase (-2*iu) 1=zeta := by
  have p : phase iu 1=zeta := by simp [phase,iu,κ,zeta];congr 1;ring
  refine ⟨p,?_⟩
  have t : 3*iu=2*(Real.pi:ℂ)*Complex.I := by dsimp [iu,κ];ring
  rw [←p,phase,phase,Complex.ofReal_one,mul_one,mul_one,show -2*iu=iu-3*iu by ring,
    Complex.exp_sub,t,Complex.exp_two_pi_mul_I,div_one]

theorem transport_projector (u v σ : ℝ) :
    U u v σ=phase iu σ • ((1:M)+(rotor σ-1) • proj u v) := by
  have a : phase iu σ*rotor σ=phase (-2*iu) σ := by
    unfold phase rotor iu κ;rw [←Complex.exp_add];congr 1;push_cast;ring
  have s : spectrum iu σ=phase iu σ • ((1:M)+(rotor σ-1) • basisProj) := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [spectrum,basisProj,diagonal_apply,Matrix.one_apply,-neg_mul,←a] <;> ring
  unfold U
  rw [s]
  simp only [conjBy,Matrix.mul_smul,Matrix.smul_mul,mul_add,add_mul,mul_one,(frame_inverse u v).1,proj]

theorem sigma_face (u v σ : ℝ) : wallU u v (σ+1)=zeta • wallU u v σ := by
  have spec : spectrum iu (σ+1)=zeta • spectrum iu σ := by
    have h : phase (-(iu*2)) 1=zeta := by simpa [mul_comm] using phase_shift.2
    ext i j;fin_cases i <;> fin_cases j <;> simp [spectrum,diagonal_apply,phase_add,phase_shift,h,mul_comm]
  simp [wallU,U,conjBy,spec,Matrix.mul_smul,Matrix.smul_mul]

theorem u_face (u v σ : ℝ) : wallU (u+1) v σ*clock=clock*wallU u v σ := by
  have p (θ : ℝ) : proj (u+1) θ*clock=clock*proj u θ := by
    let c : Fin 3→ℂ := ![1,zeta,zeta^2]
    have unit : star zeta*zeta=1 := by
      rw [mul_comm,←phase_shift.1,phase_star,iu_conj,phase_cancel]
    have un (j : Fin 3) : star (c j)*c j=1 := by
      fin_cases j
      · change star (1:ℂ)*1=1; simp
      · exact unit
      · change star (zeta^2)*zeta^2=1
        rw [star_pow,←mul_pow,unit,one_pow]
    have eq (i : Fin 3) : n (u+1) θ i=c i*n u θ i := by
      fin_cases i <;> simp [c,n,phase_add,phase_shift] <;> ring
    ext i j
    change (proj (u+1) θ*diagonal c) i j=(diagonal c*proj u θ) i j
    simp only [Matrix.mul_diagonal,Matrix.diagonal_mul,projector_entries,eq,star_mul]
    calc _ = (c i*n u θ i*star (n u θ j))*(star (c j)*c j) := by ring
         _ = _ := by rw [un,mul_one];ring
  simp only [wallU,transport_projector,Matrix.smul_mul,Matrix.mul_smul,add_mul,mul_add,one_mul,mul_one,p]

theorem v_face (u σ : ℝ) : wallU u 1 σ*cycle=cycle*wallU u 0 σ := by
  have p : proj u (Real.pi/2)*cycle=cycle*proj u 0 := by
    have h : phase iu u*conj (phase iu u)=1 := by
      change phase iu u*star (phase iu u)=1
      rw [phase_star,iu_conj,phase_cancel]
    ext i j;fin_cases i <;> fin_cases j <;>
      simp [cycle,Matrix.mul_apply,Fin.sum_univ_succ,n,projector_entries,h]
  simp only [wallU,turn_high 1 (by norm_num),turn_low 0 (by norm_num),transport_projector,
    Matrix.smul_mul,Matrix.mul_smul,add_mul,mul_add,one_mul,mul_one,p]

theorem sigma_holonomy (u v : ℝ) : wallU u v 0=1 ∧ wallU u v 1=zeta • (1:M) := by
  have b : wallU u v 0=1 := by simp [wallU,transport_projector,phase,rotor]
  exact ⟨b,by simpa [b] using sigma_face u v 0⟩

end OM5.BundleProjector
