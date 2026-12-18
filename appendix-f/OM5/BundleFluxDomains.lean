module
public import OM5.BundleFluxPullback

/-! Sheet structure on the swept torus. At fixed base, the endpoint exchange
folds the z interval at 1/4. On the special base fibre the additional glide
halves the σ circle after this fold. -/
@[expose] public noncomputable section
namespace OM5.BundleFlux
open Set MeasureTheory
abbrev Torus := PhysicalWall.WallCycle

def halfTurn : UnitAddCircle := ((1/2:ℝ):UnitAddCircle)

theorem halfTurn_twice : halfTurn+halfTurn=0 := by
  change ((1/2+1/2:ℝ):UnitAddCircle)=0
  norm_num [AddCircle.coe_period]

def periodize (r : Four) : Torus×ℝ := (fun j=>(r j.castSucc:UnitAddCircle),r 3)

def flip (p : Torus×ℝ) : Torus×ℝ := (PhysicalWall.exchange p.1,1/2-p.2)
def halve (p : Torus×ℝ) : Torus×ℝ := (![-p.1 0,-p.1 1,p.1 2+halfTurn],p.2)

theorem transformations (r : Four) :
    periodize (exchange r)=flip (periodize r) ∧ periodize (glide r)=halve (periodize r) := by
  constructor <;> apply Prod.ext
  · funext j; fin_cases j <;> rfl
  · rfl
  · funext j; fin_cases j <;> rfl
  · rfl

theorem flip_involution (p : Torus×ℝ) : flip (flip p)=p := by
  apply Prod.ext
  · exact PhysicalWall.exchange_twice _
  · dsimp [flip];ring

theorem halve_involution (p : Torus×ℝ) : halve (halve p)=p := by
  apply Prod.ext
  · funext i; fin_cases i <;> simp [halve,add_assoc,halfTurn_twice]
  · rfl

theorem commute (p : Torus×ℝ) : flip (halve p)=halve (flip p) := by
  have n : -halfTurn=halfTurn := neg_eq_of_add_eq_zero_left halfTurn_twice
  apply Prod.ext
  · funext i; fin_cases i
    · change -p.1 0+halfTurn= -(p.1 0+halfTurn); rw [neg_add,n]
    · change -p.1 1+halfTurn= -(p.1 1+halfTurn); rw [neg_add,n]
    · rfl
  · rfl

def firstHalf (σ : UnitAddCircle) :=
  ∃s : ℝ, s∈Ico 0 (1/2:ℝ) ∧ (s:UnitAddCircle)=σ

private theorem firstHalf_real (r : ℝ) (hr : r ∈ Ico 0 1) :
    firstHalf (r:UnitAddCircle) ↔ r<1/2 := by
  constructor
  · rintro ⟨s,hs,e⟩
    have b (t : ℝ) (a : t∈Ico 0 (1:ℝ)) : t∈Ico (0:ℝ) (0+1) := by simpa using a
    have eq : s=r := (AddCircle.coe_eq_coe_iff_of_mem_Ico (p:=(1:ℝ)) (b s ⟨hs.1,by linarith only [hs.2]⟩) (b r hr)).mp e
    exact eq ▸ hs.2
  · exact fun h=>⟨r,⟨hr.1,h⟩,rfl⟩

theorem half_toggle (σ : UnitAddCircle) : firstHalf (σ+halfTurn) ↔ ¬firstHalf σ := by
  obtain ⟨r,hr,rfl⟩:= AddCircle.eq_coe_Ico σ
  rw [firstHalf_real r hr]
  by_cases h : r<1/2
  · have b : r+1/2∈Ico 0 (1:ℝ) := ⟨by linarith only [hr.1],by linarith only [h]⟩
    change firstHalf ((r+1/2:ℝ):UnitAddCircle) ↔ _
    rw [firstHalf_real _ b]; constructor <;> intro e <;> linarith only [hr.1,h,e]
  · have b : r-1/2∈Ico 0 (1:ℝ) := ⟨by linarith only [h],by linarith only [hr.2]⟩
    have coe : (r:UnitAddCircle)+halfTurn=((r-1/2:ℝ):UnitAddCircle) := by
      change ((r+1/2:ℝ):UnitAddCircle)=_
      rw [show r+1/2=(r-1/2)+1 by ring,AddCircle.coe_add,AddCircle.coe_period,add_zero]
    rw [coe,firstHalf_real _ b]; constructor <;> intro e <;> linarith only [hr.2,h,e]

/-- Orbit generators are selected by two bits in the order Ω then AB. -/
def representative (p : Torus×ℝ) (e g : Bool) : Torus×ℝ :=
  let q := if e then flip p else p
  if g then halve q else q

def lower (p : Torus×ℝ) := p.2<1/4
def chamber (p : Torus×ℝ) := lower p ∧ firstHalf (p.1 2)

theorem unique_lower (p : Torus×ℝ) (reg : p.2≠1/4) :
    ∃! e : Bool, lower (representative p e false) := by
  have h : lower (flip p) ↔ ¬lower p := by unfold lower flip; dsimp; rcases lt_or_gt_of_ne reg with l|l <;> constructor <;> intro a <;> linarith
  by_cases a : lower p
  · exact ⟨false,a,fun e he=>by cases e <;> simp_all [representative]⟩
  · exact ⟨true,h.mpr a,fun e he=>by cases e <;> simp_all [representative]⟩

theorem unique_chamber (p : Torus×ℝ) (reg : p.2≠1/4) :
    ∃! bits : Bool×Bool, chamber (representative p bits.1 bits.2) := by
  obtain ⟨e,he,eu⟩ := unique_lower p reg
  let q := representative p e false
  have h (b : Bool) (g : Bool) : lower (representative p b g) ↔ lower (representative p b false) := by
    cases g <;> rfl
  have s : ∃! g : Bool, firstHalf ((representative p e g).1 2) := by
    by_cases low : firstHalf (q.1 2)
    · refine ⟨false,low,?_⟩
      intro g hg; cases g
      · rfl
      · exact False.elim ((half_toggle _).mp hg low)
    · refine ⟨true,(half_toggle _).mpr low,?_⟩
      intro g hg; cases g
      · exact False.elim (low hg)
      · rfl
  obtain ⟨g,hg,gu⟩ := s
  refine ⟨(e,g),⟨(h _ _).mpr he,hg⟩,?_⟩
  rintro ⟨e',g'⟩ ⟨hz,hs⟩
  have ee : e'=e := eu _ ((h _ _).mp hz)
  subst e'
  exact Prod.ext rfl (gu _ hs)

theorem seam_null : volume ({1/4} : Set ℝ) = 0 := measure_singleton _

end OM5.BundleFlux
