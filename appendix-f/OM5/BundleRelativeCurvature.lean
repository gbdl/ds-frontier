module
public import OM5.BundleRelativePhysical

/-! Smooth collar representative of the integral flux change. The
ambient four-form is 8 du ∧ dv ∧ ds ∧ dR(z), for the smooth R constructed
above. Its primitive difference and both physical integrals are explicit. -/
@[expose] public noncomputable section
namespace OM5.BundleRelative
open BundleFlux ModeInventory MeasureTheory

theorem d_flatten (z : ℝ) : HasDerivAt flatten (deriv flatten z) z :=
  ((smooth_flatten 1).differentiable (by norm_num) z).hasDerivAt

theorem d_period (k : ℤ) (z : ℝ) : deriv flatten (z+(k:ℝ)/4)=deriv flatten z := by
  have h := (d_flatten (z+(k:ℝ)/4)).comp z ((hasDerivAt_id z).add_const ((k:ℝ)/4))
  have e : (flatten ∘ (fun u : ℝ=>u+(k:ℝ)/4))=fun u=>flatten u+(k:ℝ)/4 := funext (flatten_period k)
  change HasDerivAt (flatten ∘ (fun u : ℝ=>u+(k:ℝ)/4)) _ z at h
  rw [e,mul_one] at h
  exact h.unique ((d_flatten z).add_const _)

theorem d_even (z : ℝ) : deriv flatten (-z)=deriv flatten z := by
  have h := (d_flatten (-z)).comp z ((hasDerivAt_id z).neg)
  have e : (flatten ∘ (fun u : ℝ=> -u))=fun u=> -flatten u := funext flatten_neg
  change HasDerivAt (flatten ∘ (fun u : ℝ=> -u)) _ z at h
  rw [e,mul_neg,mul_one] at h
  exact neg_injective (h.unique (d_flatten z).neg)

theorem d_collar (k : ℤ) (z : ℝ) (h : |z-(k:ℝ)/4|<1/16) : deriv flatten z=0 := by
  have e : flatten =ᶠ[nhds z] fun _=>(k:ℝ)/4 := by
    filter_upwards [IsOpen.mem_nhds (isOpen_lt (continuous_abs.comp (continuous_id.sub continuous_const))
        continuous_const) h] with t ht
    exact flatten_band k ht.le
  rw [e.deriv_eq];simp

def ambientJac (v : Fin 4→Seven) := jac (fun j i=>v j (transverseAxes i))
def smoothForm (p : Seven) (v : Fin 4→Seven) := (8*deriv flatten (p 6))*ambientJac v

theorem normal_change (g : Generator) (v : Fin 4→Seven) :
    ambientJac (fun j=>tangent g (v j))=signed (cParity g) (ambientJac v) := by
  let s : Four := fun i=>signed (flipAxis g i) 1
  have E : (Matrix.of (fun i j : Fin 4=>tangent g (v j) (transverseAxes i)))=
      Matrix.of (fun i j : Fin 4=>s i * v j (transverseAxes i)) := by
    ext i j;cases g <;> fin_cases i <;> simp [s,signed,flipAxis,transverseAxes,flipSlot,tangent]
  unfold ambientJac jac
  rw [E]
  have D := Matrix.det_mul_column s (Matrix.of fun i j=>v j (transverseAxes i))
  simp only [Matrix.of_apply] at D
  rw [D]
  cases g <;> simp [s,signed,cParity,flipAxis,flipSlot,transverseAxes,Fin.prod_univ_succ]

theorem smooth_descent (g : Generator) (p : Seven) (v : Fin 4→Seven) :
    smoothForm (coverMap g p) (fun j=>tangent g (v j))=signed (cParity g) (smoothForm p v) := by
  have hz : deriv flatten ((coverMap g p) 6)=deriv flatten (p 6) := by
    cases g
    · rfl
    · rfl
    · exact d_even _
    · have e:=d_period 2 (-(p 6))
      rw [d_even] at e
      convert e using 2
      change 1/2-p 6= -p 6+(2:ℤ)/4
      push_cast;ring
  simp only [smoothForm,hz,normal_change]
  cases cParity g <;> simp [signed]

theorem smooth_deck (j : Fin 7→ℤ) (p : Seven) (v : Fin 4→Seven) :
    smoothForm (deck j p) (fun a=>deckTangent j (v a))=smoothForm p v := by
  have E : ambientJac (fun a=>deckTangent j (v a))=ambientJac v := by
    apply congrArg jac;funext a i;fin_cases i <;> simp [deckTangent,transverseAxes]
  have h:=d_period (4*j 6) (p 6)
  simpa [smoothForm,deck,E] using congrArg (fun x : ℝ=>8*x*ambientJac v) h

/-- In the coordinate order u,v,s,z, d(b du∧dv∧ds) has coefficient
−b'. This primitive compares the collar-fixed smooth form with the
homogeneous four-form at every point, for all ambient test vectors. -/
def primitiveCoefficient (z : ℝ) := -8*(flatten z-z)

theorem exact_change (p : Seven) (v : Fin 4→Seven) :
    smoothForm p v-8*ambientJac v= -deriv primitiveCoefficient (p 6)*ambientJac v := by
  have d:=((d_flatten (p 6)).sub (hasDerivAt_id (p 6))).const_mul (-8)
  change HasDerivAt primitiveCoefficient _ (p 6) at d
  rw [d.deriv];unfold smoothForm;ring

theorem smooth_band (k : ℤ) (p : Seven) (v : Fin 4→Seven) (hz : |p 6-(k:ℝ)/4|<1/16) :
    smoothForm p v=0 := by simp [smoothForm,d_collar k _ hz]

theorem pulled_form (r : Four) (x y : ℝ) :
    smoothForm (embed x y r) (fun i=>push (basisVector i))=8*deriv flatten (r 3) := by
  change 8*deriv flatten (r 3)*jac (fun j i=>push (basisVector j) (transverseAxes i))=_
  have eq : (fun j i=>push (basisVector j) (transverseAxes i))=basisVector := by
    funext j i;fin_cases i <;> rfl
  rw [eq,jac_basis,mul_one]

theorem smooth_measurements :
    genericIntegral (fun r=>smoothForm (embed 0 0 r) (fun i=>push (basisVector i)))=2 ∧
    smallIntegral (fun r=>smoothForm (embed (1/4) (1/4) r) (fun i=>push (basisVector i)))=1 := by
  have reg : Continuous (deriv flatten) := (smooth_flatten 1).continuous_deriv (by norm_num)
  have f0 : flatten 0=0 := by simpa using flatten_band 0 (z:=0) (by norm_num)
  have f1 : flatten (1/4)=1/4 := by simpa using flatten_band 1 (z:=1/4) (by norm_num)
  have i : (∫ z in (0:ℝ)..(1/4),8*deriv flatten z)=2 := by
    rw [intervalIntegral.integral_const_mul,intervalIntegral.integral_eq_sub_of_hasDerivAt (fun z _=>d_flatten z) (reg.intervalIntegrable ..),f0,f1];norm_num
  simp only [genericIntegral,smallIntegral,cellIntegral,pulled_form]
  change (∫ _u in (0:ℝ)..1,∫ _v in (0:ℝ)..1,∫ _s in (0:ℝ)..1,∫ z in (0:ℝ)..(1/4),8*deriv flatten z)=2 ∧
    (∫ _u in (0:ℝ)..1,∫ _v in (0:ℝ)..1,∫ _s in (0:ℝ)..(1/2),∫ z in (0:ℝ)..(1/4),8*deriv flatten z)=1
  rw [i];norm_num [smul_eq_mul]

end OM5.BundleRelative
