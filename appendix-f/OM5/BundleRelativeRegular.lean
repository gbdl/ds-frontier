module
public import OM5.BundleRelativeFree
public import Mathlib.Topology.Covering.Quotient

/-! Proper discontinuity of the effective physical affine group and
ordinary singular descent everywhere outside the quarter-z planes. -/
@[expose] public noncomputable section
namespace OM5.BundleRelative
open ModeInventory BundleFlux Topology Set
open scoped Classical

def affineGroup : Subgroup (Seven ≃ₜ Seven) where
  carrier:=Set.range wordMap
  one_mem':=⟨.one,rfl⟩
  mul_mem':=by rintro a b ⟨v,rfl⟩ ⟨w,rfl⟩;exact ⟨.thenDo w v,rfl⟩
  inv_mem':=by rintro a ⟨w,rfl⟩;exact ⟨.inv w,rfl⟩

private def coordFrame (g : affineGroup) := wordFrame (g.property.choose)
private theorem coord_apply (g : affineGroup) (p : Seven) :
    g • p=applyFrame (coordFrame g) p := by
  have e := frame_formula g.property.choose p
  rw [g.property.choose_spec] at e
  exact e

theorem offset_bound (f : Frame) (p q : Seven) {M : ℝ} (hm : 0≤M)
    (hp : ∀i, |p i|≤M) (hq : ∀i,|q i|≤M) (h : applyFrame f p=q) (i : Fin 7) :
    |(f.offset i:ℝ)| ≤ 4*M+16*M^2 := by
  have s (j : Fin 7) : |(sg f j:ℝ)|=1 := by
    have sq : (sg f j:ℝ)*(sg f j:ℝ)=1 := by exact_mod_cast sg_sq f j
    rcases mul_self_eq_one_iff.mp sq with t|t <;> simp [t]
  have a (j : Fin 7) : |q j-(sg f j:ℝ)*p j|≤2*M := by
    calc _≤|q j|+|(sg f j:ℝ)*p j| := abs_sub _ _
         _≤2*M := by rw [abs_mul,s,one_mul];linarith only [hp j,hq j]
  have e (j : Fin 7) := congrFun h j
  have zero : (f.offset 0:ℝ)=2*(q 0-(sg f 0:ℝ)*p 0) := by
    have := e 0;simp [applyFrame] at this;linarith
  have ox : |(f.offset 0:ℝ)|≤4*M := by rw [zero,abs_mul];norm_num;linarith only [a 0]
  by_cases hi : i=4
  · have f4 := e i
    simp [applyFrame,hi] at f4
    have ex : (f.offset i:ℝ)=2*((q i-(sg f i:ℝ)*p i)+2*(f.offset 0:ℝ)*(sg f 1:ℝ)*p 1) := by
      subst i;linarith
    have shear : |2*(f.offset 0:ℝ)*(sg f 1:ℝ)*p 1|≤8*M^2 := by
      rw [abs_mul,abs_mul,abs_mul,s,mul_one,abs_of_pos (by norm_num : 0<(2:ℝ))]
      calc 2*|(f.offset 0:ℝ)| * |p 1| ≤ 2*(4*M)*M := by gcongr;exact hp 1
           _ = _ := by ring
    rw [ex,abs_mul,abs_of_pos (by norm_num : 0<(2:ℝ))]
    linarith only [abs_add_le (q i-(sg f i:ℝ)*p i) (2*(f.offset 0:ℝ)*(sg f 1:ℝ)*p 1),a i,shear]
  · have fi := e i;simp [applyFrame,hi] at fi
    have ex : (f.offset i:ℝ)=2*(q i-(sg f i:ℝ)*p i) := by linarith
    rw [ex,abs_mul,abs_of_pos (by norm_num : 0<(2:ℝ))]
    linarith only [a i,sq_nonneg M]

instance : ContinuousConstSMul affineGroup Seven where
  continuous_const_smul g := g.val.continuous

/-- Compact sets can meet only finitely many distinct translates of another
compact set. Distinct spellings of the same homeomorphism count only once. -/
instance physical_proper : ProperlyDiscontinuousSMul affineGroup Seven where
  finite_disjoint_inter_image := by
    intro K L hK hL
    obtain ⟨c,hc⟩:=hK.exists_bound_of_continuousOn (f:=id) continuous_id.continuousOn
    obtain ⟨d,hd⟩:=hL.exists_bound_of_continuousOn (f:=id) continuous_id.continuousOn
    let M:=max 0 (max c d)
    have m0 : 0≤M := le_max_left _ _
    let N : ℤ:=⌈4*M+16*M^2⌉
    let T:= {g : affineGroup | ((g • ·) '' K ∩ L).Nonempty}
    have bounded (g : T) (i : Fin 7) : (coordFrame g.val).offset i∈Set.Icc (-N) N := by
      obtain ⟨q,⟨p,hp,rfl⟩,hq⟩ := g.property
      have U (j : Fin 7) : |p j|≤M := by
        grw [←Real.norm_eq_abs,norm_le_pi_norm p j]
        exact (hc p hp).trans ((le_max_left c d).trans (le_max_right _ _))
      have V (j : Fin 7) : |(g.val • p) j|≤M := by
        grw [←Real.norm_eq_abs,norm_le_pi_norm (g.val • p) j]
        exact (hd _ hq).trans ((le_max_right c d).trans (le_max_right _ _))
      have e:=offset_bound (coordFrame g.val) p (g.val • p) m0 U V (coord_apply _ _).symm i
      have bound : |((coordFrame g.val).offset i:ℝ)|≤(N:ℝ) := e.trans (Int.le_ceil _)
      exact_mod_cast abs_le.mp bound
    let encode (g : T) : Bool×Bool×Bool×(Fin 7→Set.Icc (-N) N) :=
      let f:=coordFrame g.val
      (f.a,f.b,f.z,fun i=>⟨f.offset i,bounded g i⟩)
    have inj : Function.Injective encode := by
      intro g h e
      have f : coordFrame g.val=coordFrame h.val := by
        cases fg : coordFrame g.val with | mk a b z off =>
         cases fh : coordFrame h.val with | mk a' b' z' off' =>
          have aa:=congrArg (fun v=>v.1) e
          have bb:=congrArg (fun v=>v.2.1) e
          have zz:=congrArg (fun v=>v.2.2.1) e
          have oo (i : Fin 7) := congrArg (fun v=>(v.2.2.2 i).val) e
          simp [encode,fg,fh] at aa bb zz oo
          rw [aa,bb,zz,funext oo]
      apply Subtype.ext;apply Subtype.ext;apply Homeomorph.ext;intro p
      exact (coord_apply g.val p).trans ((congrArg (fun v=>applyFrame v p) f).trans (coord_apply h.val p).symm)
    exact Finite.of_injective encode inj

theorem effective_orbits (p q : Seven) : projection p=projection q ↔ p∈MulAction.orbit affineGroup q := by
  constructor
  · intro eq;obtain ⟨w,h⟩ := Quotient.exact (s:=orbitSpace) eq.symm
    exact ⟨⟨wordMap w,⟨w,rfl⟩⟩,h⟩
  · rintro ⟨g,rfl⟩; obtain ⟨w,h⟩:=g.property
    change projection (g.val q)=projection q
    rw [←h];exact same_projection w q

/-- Regularity needed for ordinary simplex lifting holds at every point
away from the four families of quarter-z planes. -/
theorem regular_off_planes (p : Seven) (off : ∀k : ℤ,p 6≠(k:ℝ)/4) : projection p∈regular := by
  have quotientMap : IsQuotientMap projection := isQuotientMap_quotient_mk'
  have cov:=quotientMap.isCoveringMapOn_of_properlyDiscontinuousSMul
    (G:=affineGroup) (fun {p q}=>effective_orbits p q)
  apply cov
  refine ⟨p,?_,rfl⟩
  apply bot_unique
  intro g hg
  obtain ⟨w,h⟩:=g.property
  have fixed : wordMap w p=p := by rw [h];exact hg
  have e:=free_off_planes p off w fixed
  have idg : g=1 := Subtype.ext (h.symm.trans e)
  simp [idg]

theorem parity_geometry (w : Word) : parity w=(wordFrame w).z := by
  induction w with
  | one => rfl
  | glide g => cases g <;> rfl
  | nil _ => rfl
  | inv w ih => exact ih
  | thenDo w v ih iv => exact congrArg₂ xor ih iv

theorem fixed_parity {w : Word} {p : Seven} (off : ∀k : ℤ,p 6≠(k:ℝ)/4)
    (fixed : wordMap w p=p) : parity w=false := by
  rw [parity_geometry]
  cases hz : (wordFrame w).z
  · rfl
  · have e := congrFun ((frame_formula w p).symm.trans fixed) 6
    simp [applyFrame,sg,sgn,hz] at e
    exfalso;apply off ((wordFrame w).offset 6);linarith

/-- Choosing a point of the sheet identifies its coefficient group without
residual sign ambiguity. In particular the integral fibre has no quotient
by n∼−n anywhere off the quarter planes. -/
theorem fibre_injective {R : Type*} [AddCommGroup R] (p : Seven) (off : ∀k : ℤ,p 6≠(k:ℝ)/4) :
    Function.Injective (fun r : R=>Quotient.mk (coeffOrbit R) (p,r)) := by
  intro a b e
  obtain ⟨w,f,h⟩:=Quotient.exact e
  change wordMap w p=p at f
  change signed (parity w) a=b at h
  simpa [fixed_parity off f,signed] using h

theorem regular_or_collar (p : Seven) : projection p∈regular ∨ ∃k : ℤ,nearPlane k p := by
  by_cases h : ∀k : ℤ,p 6≠(k:ℝ)/4
  · exact Or.inl (regular_off_planes p h)
  · push Not at h
    obtain ⟨k,e⟩:=h
    exact Or.inr ⟨k,by simp [nearPlane,e]⟩

/-- Every point where the smooth relative translation is nonzero is
evenly covered by the physical quotient, including on the small sweep. -/
theorem support_regular (p : Seven) (v : Fin 4→Seven) (h : smoothForm p v≠0) :
    projection p∈regular := by
  apply regular_off_planes
  intro k eq
  exact h (smooth_band k p v (by simp [eq]))

end OM5.BundleRelative
