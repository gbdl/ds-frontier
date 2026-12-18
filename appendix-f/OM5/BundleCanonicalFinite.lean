module
public import OM5.BundleMappingExplicitCylinder

/-! The finite holonomy of the smaller wall. The fixed lifts factor
through the same finite group as their differential cup representative.
The coordinate period twelve accommodates the magnetic quarter turns,
the electric thirds and the semidirect-product involution. -/
@[expose] public noncomputable section
namespace OM5.BundleCanonical
open BundleMapping
open BundleHolonomy (H M)
open BundleDeterminantLift (circle)
set_option backward.isDefEq.respectTransparency false

@[ext] structure Residue where
  u : ZMod 12
  v : ZMod 12
  s : ZMod 12
  deriving DecidableEq, Fintype

def proj (g : Deck) : Residue := ⟨g.u,g.v,g.s⟩
def rep (a : Residue) : Deck := ⟨a.u.val,a.v.val,a.s.val⟩

@[simp] theorem proj_rep (a : Residue) : proj (rep a)=a := by
  ext <;> simp [proj,rep]

private theorem signs (s : ℤ) : sign ((s : ZMod 12).val : ℤ)=sign s := by
  rw [ZMod.val_intCast];unfold sign;split_ifs <;> omega

def prod (a b : Residue) : Residue := ⟨a.u+((sign a.s.val:ℤ):ZMod 12)*b.u,
  a.v+((sign a.s.val:ℤ):ZMod 12)*b.v,a.s+b.s⟩
instance : Mul Residue := ⟨prod⟩
instance : One Residue := ⟨proj 1⟩
instance : Inv Residue := ⟨fun a=>proj (rep a)⁻¹⟩

theorem proj_mul (g h : Deck) : proj (g*h)=proj g*proj h := by
  change proj (compose g h)=prod (proj g) (proj h)
  ext <;> simp only [proj,prod,compose,Int.cast_add,Int.cast_mul,signs]

instance : Group Residue where
  mul_assoc a b c := by
    rw [←proj_rep a,←proj_rep b,←proj_rep c,←proj_mul,←proj_mul,←proj_mul,←proj_mul,mul_assoc]
  one_mul a := by
    change proj 1*a=a
    rw [←proj_rep a,←proj_mul,one_mul]
  mul_one a := by
    change a*proj 1=a
    rw [←proj_rep a,←proj_mul,mul_one]
  inv_mul_cancel a := by
    change proj (rep a)⁻¹*a=proj 1
    conv_lhs => rhs;rw [←proj_rep a]
    rw [←proj_mul,inv_mul_cancel]

def project : Deck→*Residue where
  toFun := proj
  map_mul' := proj_mul
  map_one' := rfl

theorem thirds_respect {m n : ℤ} (e : (m:ZMod 12)=n) : (m:Colour)=n := by
  have h := (ZMod.intCast_eq_intCast_iff' m n 12).mp e
  apply (ZMod.intCast_eq_intCast_iff' m n 3).mpr
  omega

theorem same_words {g h : Deck} (eq : proj g=proj h) : suWords g=suWords h := by
  have u:=thirds_respect (congrArg Residue.u eq)
  have v:=thirds_respect (congrArg Residue.v eq)
  have s:=thirds_respect (congrArg Residue.s eq)
  have signsEq : sign g.s=sign h.s := by
    have e:=congrArg (fun a : Residue=>sign (a.s.val:ℤ)) eq
    simpa only [proj,signs] using e
  change (g.u:Colour)=(h.u:Colour) at u
  change (g.v:Colour)=(h.v:Colour) at v
  change (g.s:Colour)=(h.s:Colour) at s
  have w : wordMatrix g=wordMatrix h := by
    ext i j; unfold wordMatrix position centralExponent;rw [u,v,s,signsEq]
  funext i;apply Subtype.ext
  change blockWords g i=blockWords h i
  simp only [blockWords,bareWord,w,s]

def electricRep : Residue→*H where
  toFun a:=wallRepresentation (rep a)
  map_one' := by
    change BundleHolonomy.mapH (suWords (rep (proj 1)))=1
    rw [same_words (proj_rep _)]
    exact wallRepresentation.map_one
  map_mul' a b := by
    rw [←map_mul]; apply congrArg BundleHolonomy.mapH
    apply same_words;rw [proj_rep,proj_mul,proj_rep,proj_rep]

theorem electric_pullback (g : Deck) : electricRep (proj g)=wallRepresentation g :=
  congrArg BundleHolonomy.mapH (same_words (proj_rep _))

/-- The real logarithm of each magnetic line has denominator four. -/
def magneticNumerator (i : Fin 3) (g : Deck) :=
  2*coeff (lines 1 i) g+(![1,-1,0] : Fin 3→ℤ) i*g.s

theorem magnetic_log (i : Fin 3) (g : Deck) :
    lift (lines 1 i) (referencePhases i) g=(magneticNumerator i g:ℝ)/4 := by
  unfold lift magneticNumerator;push_cast;fin_cases i <;> simp [referencePhases] <;> ring

theorem respect_coeff (w : Weight) {g h : Deck} (eq : proj g=proj h) :
    (coeff w g:ZMod 12)=coeff w h := by
  have u : (g.u:ZMod 12)=h.u := congrArg Residue.u eq
  have v : (g.v:ZMod 12)=h.v := congrArg Residue.v eq
  simp [coeff,u,v]

theorem respect_magnetic (i : Fin 3) {g h : Deck} (eq : proj g=proj h) :
    (magneticNumerator i g:ZMod 12)=magneticNumerator i h := by
  have s : (g.s:ZMod 12)=h.s := congrArg Residue.s eq
  simp [magneticNumerator,respect_coeff _ eq,s]

theorem same_magnetic {g h : Deck} (eq : proj g=proj h) :
    magneticLines 1 referencePhases g = magneticLines 1 referencePhases h := by
  apply congrArg Matrix.diagonal;funext i
  rw [magnetic_log,magnetic_log]
  obtain ⟨n,hn⟩:=(ZMod.intCast_eq_intCast_iff_dvd_sub _ _ 12).mp (respect_magnetic i eq)
  have e : (magneticNumerator i h:ℝ)/4=(magneticNumerator i g:ℝ)/4+(3*n:ℤ) := by
    have d : (magneticNumerator i h:ℝ)-(magneticNumerator i g:ℝ)=12*(n:ℝ) := by exact_mod_cast hn
    push_cast;linarith
  rw [e,BundleDeterminantLift.circle_add,BundleDeterminantLift.circle_int,mul_one]

def magneticRep (a : Residue) : M := magneticLines 1 referencePhases (rep a)

theorem magnetic_pullback (g : Deck) : magneticRep (proj g)=magneticLines 1 referencePhases g :=
  same_magnetic (proj_rep _)

theorem magnetic_mul (a b : Residue) : magneticRep (a*b)=magneticRep a*magneticRep b := by
  unfold magneticRep
  rw [←magnetic_lines_law]
  exact same_magnetic (by rw [proj_rep,proj_mul,proj_rep,proj_rep])

/-- Write the actual determinant/Whitney representative in twelfths. -/
def numerator (g h k : Deck) : ℤ := 4*mixedInteger g h k+
  3*(magneticNumerator 0 g*bock (lines 1 1) h k + magneticNumerator 0 g*bock (lines 1 2) h k+
     magneticNumerator 1 g*bock (lines 1 2) h k)

def twelfths : ℤ→+Turns where
  toFun n:=↑((n:ℝ)/12)
  map_zero' := by simp
  map_add' a b := by rw [←AddCircle.coe_add];congr 1;push_cast;ring

theorem actual_phase (g h k : Deck) (y : ℝ) :
    chernEvaluation 1 y g h k=twelfths (numerator g h k) := by
  rw [chernEvaluation,determinant_mixed]
  unfold mixed thirds flatLines cup twelfths
  simp only [magnetic_log,AddMonoidHom.coe_mk,ZeroHom.coe_mk,←AddCircle.coe_add]
  congr 1;unfold numerator;push_cast;ring

private theorem parity_rep (g : Deck) : parity (rep (proj g))=parity g := by
  unfold parity rep proj;simp only [ZMod.val_intCast];omega

private theorem twelfths_eq {a b : ℤ} (e : (a:ZMod 12)=b) : twelfths a=twelfths b := by
  obtain ⟨n,hn⟩:=(ZMod.intCast_eq_intCast_iff_dvd_sub _ _ 12).mp e
  have d : (b:ℝ)/12=(a:ℝ)/12+(n:ℝ) := by
    have hr : (b:ℝ)-(a:ℝ)=12*(n:ℝ) := by exact_mod_cast hn
    linarith
  change (↑((a:ℝ)/12):Turns)=↑((b:ℝ)/12)
  rw [d,AddCircle.coe_add];simp

def finiteNumerator (a b c : Residue) : ℤ := numerator (rep a) (rep b) (rep c)
def phase (a b c : Residue) : Turns := twelfths (finiteNumerator a b c)

theorem phase_pullback (g h k : Deck) (y : ℝ) : phase (proj g) (proj h) (proj k)=chernEvaluation 1 y g h k := by
  rw [actual_phase];apply twelfths_eq
  have p (a : Deck) : proj (rep (proj a))=proj a := proj_rep _
  have s (a : Deck) : sign (rep (proj a)).s=sign a.s := signs _
  have u (a : Deck) : ((rep (proj a)).u:ZMod 12)=a.u := congrArg Residue.u (p a)
  have v (a : Deck) : ((rep (proj a)).v:ZMod 12)=a.v := congrArg Residue.v (p a)
  have t (a : Deck) : ((rep (proj a)).s:ZMod 12)=a.s := congrArg Residue.s (p a)
  simp [finiteNumerator,numerator,mixedInteger,multiplier,bock,respect_magnetic _ (p _),
    respect_coeff _ (p _),s,u,v,t,parity_rep]

end OM5.BundleCanonical
