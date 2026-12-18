module
public import OM5.BundleBoxCharacter
public import Mathlib.Algebra.FreeAbelianGroup.Finsupp

/-! Cubical cycles for the disk calculation. Smoothness means that
the parametrization has a smooth lift to ℝ² × ℂ. Cubes with the same
parametrization in the base are identical, independent of the lift.
Differential characters act on cycles. -/
@[expose] public noncomputable section
namespace OM5.BundleCycle
open BundleFilling
abbrev Domain (n : ℕ) := Fin n→ℝ
abbrev Cover := ℝ × ℝ × ℂ
def project (p : Cover) : Target := ((p.1:UnitAddCircle),(p.2.1:UnitAddCircle),p.2.2)
def Cell (n : ℕ) := {c : Domain n→Target // ∃ s : Domain n→Cover,
  (∀k:ℕ,ContDiff ℝ k s) ∧ c=project ∘ s}
abbrev Chains (n : ℕ) := FreeAbelianGroup (Cell n)
abbrev gen {n : ℕ} (c : Cell n) := FreeAbelianGroup.of c

def face {n : ℕ} (c : Cell (n+1)) (i : Fin (n+1)) (t : ℝ) : Cell n :=
  ⟨fun p=>c.1 (i.insertNth t p),by
    obtain ⟨s,reg,h⟩ := c.2
    refine ⟨fun p=>s (i.insertNth t p),?_,?_⟩
    · intro d
      apply (reg d).comp
      apply contDiff_pi.mpr
      intro j
      refine i.succAboveCases ?_ (fun k=>?_) j
      · simpa using (contDiff_const : ContDiff ℝ d (fun _ : Domain n=>t))
      · simpa using (show ContDiff ℝ d (fun p : Domain n=>p k) by fun_prop)
    · simp [h,Function.comp_def]⟩

def d3 : Chains 3→+Chains 2 := FreeAbelianGroup.lift fun c=>
  gen (face c 0 1)-gen (face c 0 0)-(gen (face c 1 1)-gen (face c 1 0))+
    (gen (face c 2 1)-gen (face c 2 0))
abbrev Cycles := d3.ker

def disk : Cell 4 := ⟨fun p=>polar (p 0) (p 1) (p 2) (p 3),by
  refine ⟨fun p=>(p 1,p 2,(p 0:ℂ)*Complex.exp ((2*Real.pi*(p 3):ℝ)*Complex.I)),?_,rfl⟩
  intro d
  have ofr : ContDiff ℝ d Complex.ofReal := Complex.ofRealCLM.contDiff
  fun_prop⟩
def outer : Cell 3 := face disk 0 1
def center : Cell 3 := face disk 0 0

private theorem insert2_0 (p : Domain 2) (t : ℝ) : (Fin.insertNth (0:Fin 3) t p : Domain 3)=![t,p 0,p 1] := by
  apply Fin.insertNth_eq_iff.mpr
  exact ⟨rfl, by funext j;fin_cases j <;> rfl⟩

private theorem insert2_1 (p : Domain 2) (t : ℝ) : (Fin.insertNth (1:Fin 3) t p : Domain 3)=![p 0,t,p 1] := by
  apply Fin.insertNth_eq_iff.mpr
  exact ⟨rfl, by funext j;fin_cases j <;> rfl⟩

private theorem insert2_2 (p : Domain 2) (t : ℝ) : (Fin.insertNth (2:Fin 3) t p : Domain 3)=![p 0,p 1,t] := by
  apply Fin.insertNth_eq_iff.mpr
  exact ⟨rfl, by funext j;fin_cases j <;> rfl⟩

private theorem insert3_0 (p : Domain 3) (t : ℝ) : (Fin.insertNth (0:Fin 4) t p : Domain 4)=![t,p 0,p 1,p 2] := by
  apply Fin.insertNth_eq_iff.mpr
  exact ⟨rfl, by funext j;fin_cases j <;> rfl⟩

private theorem insert3_1 (p : Domain 3) (t : ℝ) : (Fin.insertNth (1:Fin 4) t p : Domain 4)=![p 0,t,p 1,p 2] := by
  apply Fin.insertNth_eq_iff.mpr
  exact ⟨rfl, by funext j;fin_cases j <;> rfl⟩

private theorem insert3_2 (p : Domain 3) (t : ℝ) : (Fin.insertNth (2:Fin 4) t p : Domain 4)=![p 0,p 1,t,p 2] := by
  apply Fin.insertNth_eq_iff.mpr
  exact ⟨rfl, by funext j;fin_cases j <;> rfl⟩

private theorem insert3_3 (p : Domain 3) (t : ℝ) : (Fin.insertNth (3:Fin 4) t p : Domain 4)=![p 0,p 1,p 2,t] := by
  apply Fin.insertNth_eq_iff.mpr
  exact ⟨rfl, by funext j;fin_cases j <;> rfl⟩

private theorem polar_side (r : ℝ) (i : Fin 3) :
    face (face disk 0 r) i 1=face (face disk 0 r) i 0 := by
  apply Subtype.ext;funext p
  fin_cases i
  · simpa [face,disk,insert3_0,insert3_1,insert3_2,insert3_3,insert2_0,insert2_1,insert2_2,-Fin.insertNth_zero'] using (oriented_cell r 0 (p 0) (p 1)).1
  · simpa [face,disk,insert3_0,insert3_1,insert3_2,insert3_3,insert2_0,insert2_1,insert2_2,-Fin.insertNth_zero'] using (oriented_cell r (p 0) 0 (p 1)).2.1
  · simpa [face,disk,insert3_0,insert3_1,insert3_2,insert3_3,insert2_0,insert2_1,insert2_2,-Fin.insertNth_zero'] using (oriented_cell r (p 0) (p 1) 0).2.2.1

theorem closed (r : ℝ) : gen (face disk 0 r)∈Cycles := by
  change d3 _=0
  simp only [d3,gen,FreeAbelianGroup.lift_apply_of,polar_side,sub_self,add_zero]

def radialCycle (r : ℝ) : Cycles := ⟨gen (face disk 0 r),closed r⟩

def d4 (c : Cell 4) : Chains 3 := gen (face c 0 1)-gen (face c 0 0)-
  (gen (face c 1 1)-gen (face c 1 0))+(gen (face c 2 1)-gen (face c 2 0))-
  (gen (face c 3 1)-gen (face c 3 0))

theorem disk_boundary : d4 disk=(radialCycle 1:Chains 3)-(radialCycle 0:Chains 3) := by
  have u : face disk 1 1=face disk 1 0 := by
    apply Subtype.ext;funext p;simpa [face,disk,insert3_0,insert3_1,insert3_2,insert3_3,insert2_0,insert2_1,insert2_2,-Fin.insertNth_zero'] using (oriented_cell (p 0) 0 (p 1) (p 2)).1
  have v : face disk 2 1=face disk 2 0 := by
    apply Subtype.ext;funext p;simpa [face,disk,insert3_0,insert3_1,insert3_2,insert3_3,insert2_0,insert2_1,insert2_2,-Fin.insertNth_zero'] using (oriented_cell (p 0) (p 1) 0 (p 2)).2.1
  have s : face disk 3 1=face disk 3 0 := by
    apply Subtype.ext;funext p;simpa [face,disk,insert3_0,insert3_1,insert3_2,insert3_3,insert2_0,insert2_1,insert2_2,-Fin.insertNth_zero'] using (oriented_cell (p 0) (p 1) (p 2) 0).2.2.1
  simp only [d4,u,v,s,sub_self,add_zero,sub_zero];rfl

theorem center_degenerate (p : Domain 3) : center.1 p=center.1 (Function.update p 2 0) := by
  simpa [center,face,disk,insert3_0,insert3_1,insert3_2,insert3_3,insert2_0,insert2_1,insert2_2,-Fin.insertNth_zero'] using (oriented_cell 0 (p 0) (p 1) (p 2)).2.2.2

/-- The boundary law only uses the evaluation of a curvature form on a
four-cell. Every smooth four-cell whose boundary vanishes as a chain
must have integral curvature period. -/
structure Character (integrate : Cell 4→ℝ) where
  eval : Cycles→+UnitAddCircle
  thin : ∀ (c : Cell 3) (h : gen c∈Cycles), (∃ i,∀ p,c.1 p=c.1 (Function.update p i 0)) → eval ⟨gen c,h⟩=0
  stokes : ∀ c : Cell 4,∀ b : Cycles, (b:Chains 3)=d4 c → eval b=(integrate c:UnitAddCircle)

theorem closed_cell_integral {I : Cell 4→ℝ} (H : Character I) (c : Cell 4) (hc : d4 c=0) :
    ∃ n : ℤ, I c=(n:ℝ) := by
  have h := H.stokes c 0 (by simpa using hc.symm)
  rw [map_zero] at h
  obtain ⟨n,e⟩ := (AddCircle.coe_eq_zero_iff 1).mp h.symm
  exact ⟨n,by simpa [zsmul_eq_mul] using e.symm⟩

theorem boundary_value {I : Cell 4→ℝ} (H : Character I)
    (pullback : I disk=fillingIntegral taper) : H.eval (radialCycle 1)=((-1/3:ℝ):UnitAddCircle) := by
  have thin := H.thin center (closed 0) ⟨2,center_degenerate⟩
  change H.eval (radialCycle 0)=0 at thin
  have h := H.stokes disk (radialCycle 1-radialCycle 0) disk_boundary.symm
  simpa only [map_sub,thin,sub_zero,pullback,filled_value] using h

end OM5.BundleCycle
