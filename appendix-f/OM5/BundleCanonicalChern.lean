module
public import OM5.BundleCanonicalPairing
public import OM5.BundleCanonicalLattice

/-! A second, structural integral class on the finite group. Its magnetic
part is the Whitney sum of the products of the honest magnetic line
Bocksteins on the finite group. Its electric part is the integral Bockstein
of the actual projective lifting obstruction cupped with the circle
exponent, both modulo three. We compute its two transgressed periods.
This permits comparison to an external integral class by its restriction
to these characteristic operations. -/
@[expose] public noncomputable section
namespace OM5.BundleCanonical
open BundleMapping

def mag (i : Fin 3) (g : Residue) := magneticNumerator i (rep g)
def firstChern (i : Fin 3) (g h : Residue) := (mag i g+mag i h-mag i (g*h))/4

theorem line_bockstein (i : Fin 3) (g h : Residue) :
    mag i g+mag i h-mag i (g*h)=4*firstChern i g h := by
  have e:=lift_delta (lines 1 i) (referencePhases i) (rep g) (rep h)
  simp only [magnetic_log] at e
  have t : magneticNumerator i (rep g)+magneticNumerator i (rep h)-
       magneticNumerator i (rep g*rep h)=4*bock (lines 1 i) (rep g) (rep h) := by
    exact_mod_cast (show (magneticNumerator i (rep g):ℝ)+magneticNumerator i (rep h)-
      magneticNumerator i (rep g*rep h)=4*(bock (lines 1 i) (rep g) (rep h):ℝ) by linarith)
  have m := respect_magnetic i (show proj (rep (g*h))=proj (rep g*rep h) by rw [proj_mul];simp)
  obtain ⟨n,hn⟩:=(ZMod.intCast_eq_intCast_iff_dvd_sub _ _ 12).mp m
  change _ - magneticNumerator i (rep (g*h))=12*n at hn
  unfold mag firstChern mag;omega

theorem first_closed (i : Fin 3) (a b c : Residue) : δ₂ (firstChern i) a b c=0 := by
  have p:=line_bockstein i a b;have q:=line_bockstein i (a*b) c
  have r:=line_bockstein i a (b*c);have s:=line_bockstein i b c
  rw [mul_assoc] at q;unfold δ₂;omega

def obstruction (g h : Residue) := multiplier (rep g) (rep h)
def exponent (g : Residue) := (rep g).s

/-- The central two-class comes directly from multiplying the finite-group
matrix lifts, before projection to the diagonal-center quotient. -/
theorem finite_extension (a b : Residue) :
    suWords (rep a)*suWords (rep b)=BundleHolonomy.diagonalZ^(obstruction a b:Colour).val*suWords (rep (a*b)) := by
  rw [lifted_law];congr 1
  apply same_words;rw [proj_mul];simp

private theorem mod_mult (g h : Deck) :
    (obstruction (proj g) (proj h):Colour)=(multiplier g h:Colour) := by
  have p (a : Deck) : proj (rep (proj a))=proj a := proj_rep _
  have u := thirds_respect (congrArg Residue.u (p g))
  have v := thirds_respect (congrArg Residue.v (p h))
  change ((rep (proj g)).u:Colour)=(g.u:Colour) at u
  change ((rep (proj h)).v:Colour)=(h.v:Colour) at v
  have s : sign (rep (proj g)).s=sign g.s := by
    change sign ((g.s:ZMod 12).val:ℤ)=_;rw [ZMod.val_intCast];unfold sign;split_ifs <;> omega
  simp [obstruction,multiplier,Int.cast_mul,u,v,s]

private theorem mod_exp (g : Deck) : (exponent (proj g):Colour)=(g.s:Colour) :=
  thirds_respect (congrArg Residue.s (proj_rep (proj g)))

theorem obstruction_mod_three (a b c : Residue) : 3∣δ₂ obstruction a b c := by
  have t:=multiplier_closed (rep a) (rep b) (rep c)
  have v : ((d2 multiplier (rep a) (rep b) (rep c):ℤ):Colour)=0 := by rw [t];rfl
  apply (ZMod.intCast_zmod_eq_zero_iff_dvd _ 3).mp
  conv_lhs => rw [←proj_rep a,←proj_rep b,←proj_rep c]
  simpa only [d2,δ₂,←proj_mul,Int.cast_add,Int.cast_sub,mod_mult] using v

def δ₁ {A : Type*} [AddCommGroup A] (f : Residue→A) (a b : Residue) := f b-f (a*b)+f a

theorem exponent_mod_three (a b : Residue) : 3∣δ₁ exponent a b := by
  apply (ZMod.intCast_zmod_eq_zero_iff_dvd _ 3).mp
  conv_lhs => rw [←proj_rep a,←proj_rep b]
  simp only [δ₁,←proj_mul,Int.cast_sub,Int.cast_add,mod_exp]
  change _-(((((rep a).s+(rep b).s):ℤ):Colour))+_=0
  push_cast;ring

def magIntegral (a b c d : Residue) :=
  firstChern 0 a b*firstChern 1 c d+firstChern 0 a b*firstChern 2 c d+
    firstChern 1 a b*firstChern 2 c d

def electricIntegral (a b c d : Residue) :=
  (δ₂ obstruction a b c/3)*exponent d+obstruction a b*(δ₁ exponent c d/3)

def chernLevel (ε : ℤ) (a b c d : Residue) := electricIntegral a b c d+ε*magIntegral a b c d

def magneticCS (i j : Fin 3) (a b c : Residue) := mag i a*firstChern j b c
def electricCS (a b c : Residue) := obstruction a b*exponent c

def chernNumerator (ε : ℤ) (a b c : Residue) := 4*electricCS a b c+
  3*ε*(magneticCS 0 1 a b c+magneticCS 0 2 a b c+magneticCS 1 2 a b c)

theorem magnetic_defect (i j : Fin 3) (a b c d : Residue) :
    δ₃ (magneticCS i j) a b c d=4*firstChern i a b*firstChern j c d := by
  have f:=first_closed j b c d;have e:=line_bockstein i a b
  unfold δ₃ magneticCS δ₂ at *
  linear_combination (firstChern j c d)*e-(mag i a)*f

theorem electric_defect (a b c d : Residue) :
    δ₃ electricCS a b c d=3*electricIntegral a b c d := by
  obtain ⟨u,eu⟩:=obstruction_mod_three a b c
  obtain ⟨v,ev⟩:=exponent_mod_three c d
  unfold electricIntegral
  rw [eu,ev];simp only [Int.mul_ediv_cancel_left _ (by decide : (3:ℤ)≠0)]
  unfold δ₂ at eu;unfold δ₁ at ev;unfold δ₃ electricCS
  linear_combination exponent d*eu+obstruction a b*ev

theorem chern_defect (ε : ℤ) (a b c d : Residue) : δ₃ (chernNumerator ε) a b c d=12*chernLevel ε a b c d := by
  have e:=electric_defect a b c d
  have h:=magnetic_defect 0 1 a b c d;have i:=magnetic_defect 0 2 a b c d;have j:=magnetic_defect 1 2 a b c d
  unfold δ₃ chernNumerator chernLevel magIntegral at *
  linear_combination 4*e+3*ε*(h+i+j)

theorem chern_closed (ε : ℤ) (a b c d e : Residue) : δ₄ (chernLevel ε) a b c d e=0 := by
  have v:=complex (chernNumerator ε) a b c d e
  simp only [δ₄,chern_defect] at v
  unfold δ₄;omega

/-- A direct integral computation on the lifts of the six simplices.
The second value uses the six simplices on the twofold torus cover. -/
private def magSum (g h k : Residue) := magneticCS 0 1 g h k+magneticCS 0 2 g h k+magneticCS 1 2 g h k

private theorem measured :
    chain (fun g h k=>electricCS (proj g) (proj h) (proj k))= -1331 ∧
    torusCycle (fun g h k=>electricCS (proj g) (proj h) (proj k))=2 ∧
    chain (fun g h k=>magSum (proj g) (proj h) (proj k))=242 ∧
    torusCycle (fun g h k=>magSum (proj g) (proj h) (proj k))=0 := by decide +kernel

theorem numerator_measurements (ε : ℤ) :
    chain (fun g h k=>chernNumerator ε (proj g) (proj h) (proj k))= -5324+726*ε ∧
    torusCycle (fun g h k=>chernNumerator ε (proj g) (proj h) (proj k))=8 := by
  have ⟨a,b,c,d⟩:=measured
  have eq (g h k : Deck) : chernNumerator ε (proj g) (proj h) (proj k)=
      4*electricCS (proj g) (proj h) (proj k)+3*ε*magSum (proj g) (proj h) (proj k) := rfl
  simp only [chain,torusCycle,eq] at *
  exact ⟨by linear_combination 4*a+(3*ε)*c,by linear_combination 4*b+(3*ε)*d⟩

theorem chern_periods (ε : ℤ) :
    let T := fun g h k : Deck=>transgress (chernLevel ε) (proj g) (proj h) (proj k)
    torusCycle T=(↑(-(1/3:ℝ)):Turns) ∧ chain T=(↑(1/3+(ε:ℝ)/2:ℝ):Turns) := by
  let V (a b c : Residue) := (chernNumerator ε a b c:ℝ)/12
  have cl (a b c d : Residue) : δ₃ V a b c d=(chernLevel ε a b c d:ℝ) := by
    have t : ((δ₃ (chernNumerator ε) a b c d:ℤ):ℝ)=12*(chernLevel ε a b c d:ℝ) := by exact_mod_cast chern_defect ε a b c d
    unfold δ₃ V at *;push_cast at t;linarith
  obtain ⟨B,hB⟩:=unique_flat (chernLevel ε) (chern_closed ε) V (fun _ _ _=>0) (by intros;rw [cl];simp [δ₃])
  obtain ⟨s,t⟩:=periods_of_difference (C:=fun g h k=>twelfths (chernNumerator ε (proj g) (proj h) (proj k)))
    (D:=fun g h k=>transgress (chernLevel ε) (proj g) (proj h) (proj k)) (fun g h=>B (proj g) (proj h))
    (by intro g h k;simpa only [d2,δ₂,proj_mul,V,twelfths,AddMonoidHom.coe_mk,ZeroHom.coe_mk] using hB (proj g) (proj h) (proj k))
  dsimp only
  rw [←s,←t]
  have a : chain (fun g h k=>twelfths (chernNumerator ε (proj g) (proj h) (proj k)))=
      twelfths (-5324+726*ε) := by
    rw [←(numerator_measurements ε).1];simp [chain]
  have b : torusCycle (fun g h k=>twelfths (chernNumerator ε (proj g) (proj h) (proj k)))=twelfths 8 := by
    rw [←(numerator_measurements ε).2];simp [torusCycle]
  rw [a,b]
  have eqn (a b : ℝ) (j : ℤ) (e : a=b+j) : (↑a:Turns)=↑b := by rw [e,AddCircle.coe_add];simp
  constructor
  · apply eqn _ _ 1;norm_num
  · apply eqn _ _ (-444+60*ε)
    change ((-5324+726*ε:ℤ):ℝ)/12=_;push_cast;ring

theorem chern_pairing : pairing (chernLevel (-1))%1728=pairing level%1728 := by
  rw [wall_residue]
  have h := (chern_periods (-1)).2
  rw [small_evaluation] at h
  norm_num at h
  have s : (↑((pairing (chernLevel (-1)):ℝ)/1728-(-(1/6:ℝ))):Turns)=0 := by
    change (↑((_:ℝ)/1728):Turns)=_ at h;rw [AddCircle.coe_sub,h,AddCircle.coe_neg,sub_self]
  obtain ⟨m,e⟩ := (AddCircle.coe_eq_zero_iff 1).mp s
  simp only [zsmul_eq_mul,mul_one] at e
  have eq : pairing (chernLevel (-1))=1728*m-288 := by exact_mod_cast (show (pairing (chernLevel (-1)):ℝ)=1728*(m:ℝ)-288 by linarith)
  omega

end OM5.BundleCanonical
