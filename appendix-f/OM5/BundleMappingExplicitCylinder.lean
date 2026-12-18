module
public import OM5.BundleMappingExplicitWhitney

/-! A smooth cylinder calculation on the smaller wall in the *raw
face* convention for sections. The charged first face is ζ J, whereas
returning through it uses ζ⁻¹ J. The two adjusted spectator clocks
are interchanged when converting from the returning J basis.
The common scalar connection on the cover is −x dy/3 in turns.
Trivializing the electric face line adds −r ds/3 in the first block.
Both endpoints have equal determinants. The polynomial d²−Σc₂
is evaluated on the ambient U(3)³ cylinder between them. -/
@[expose] public noncomputable section
namespace OM5.BundleMapping
open Matrix PhysicalWall BundleHolonomy MeasureTheory
open scoped ComplexConjugate
open BundleDeterminantLift (circle circle_add circle_third c2 central)

def faceMatrix (r : ℝ) (g : Deck) (y : ℝ) : Fin 3→M :=
  ![circle (r*g.s/3) • neutralWord g y, determinantWord g y 2,determinantWord g y 1]

theorem face_action (r : ℝ) (g h : Deck) (y : ℝ) (i : Fin 3) :
    faceMatrix r g (orbitY h y) i*faceMatrix r h y i=faceMatrix r (g*h) y i := by
  have neutral (g : Deck) (y : ℝ) :
      neutralWord g y=circle ((g.s:ℝ)/3) • determinantWord g y 0 := by
    rw [circle_root];unfold neutralWord determinantWord bareWord;rw [smul_comm];rfl
  fin_cases i
  · change (circle _ • neutralWord _ _)*(circle _ • neutralWord _ _)=circle _ • neutralWord _ _
    simp_rw [neutral];rw [smul_mul,mul_smul_comm,smul_mul,mul_smul_comm,determinant_action]
    simp only [smul_smul,←circle_add];congr 2
    change _= r*((g.s+h.s:ℤ):ℝ)/3+((g.s+h.s:ℤ):ℝ)/3;push_cast;ring
  · exact determinant_action .. 
  · exact determinant_action ..

theorem raw_faces :
    faceMatrix 1 ⟨1,0,0⟩ 0= ![clock,zeta • clock,zeta^2 • clock] ∧
    faceMatrix 1 ⟨0,1,0⟩ 0= ![fibreShift,fibreShift,fibreShift] ∧
    faceMatrix 1 ⟨0,0,1⟩ 0=correctedFace := by
  have z : circle 0=1 := by simp [BundleDeterminantLift.circle]
  have e : zeta*zeta^2=1 := by linear_combination zeta_root.pow_eq_one
  have n (u v s : ℤ) : neutralWord ⟨u,v,s⟩ 0=rootValue (s:Colour) • wordMatrix ⟨u,v,s⟩ := by
    simp [neutralWord,bareWord,detLog,z]
  have d (u v s : ℤ) (i : Fin 3) : determinantWord ⟨u,v,s⟩ 0 i=blockWords ⟨u,v,s⟩ i := by simp [determinantWord,detLog,z]
  have third : circle ((3:ℝ)⁻¹)=zeta := by simpa using circle_third
  rw [corrected_glide.2.1]
  simp [faceMatrix,n,d,word_faces.1,word_faces.2.1,word_faces.2.2.1,blocks_generators.1,blocks_generators.2.1,
    blocks_generators.2.2.1,roots_zero,roots_one,smul_smul,e,z,third]

/-- In the ambient product the common determinant condition need hold
only at the endpoints: every integral angular twist preserves it.
Every factor stays unitary on the whole real family. -/
theorem face_unitary (r : ℝ) (g : Deck) (y : ℝ) (i : Fin 3) :
    faceMatrix r g y i∈unitaryGroup (Fin 3) ℂ := by
  have mult (t : ℝ) (m : M) (hm : m ∈ unitaryGroup (Fin 3) ℂ) : circle t • m ∈ unitaryGroup (Fin 3) ℂ := by
    have z : circle t*star (circle t)=1 := by
      change circle t*conj (circle t)=1
      rw [Complex.mul_conj'];simp [BundleDeterminantLift.circle,Complex.norm_exp]
    apply mem_unitaryGroup_iff.mpr
    rw [star_smul,smul_mul,mul_smul_comm,mem_unitaryGroup_iff.mp hm,smul_smul,z,one_smul]
  fin_cases i
  · change circle _ • neutralWord g y∈_
    have n : neutralWord g y=circle ((g.s:ℝ)/3) • determinantWord g y 0 := by
      rw [circle_root];unfold neutralWord determinantWord bareWord;rw [smul_comm];rfl
    rw [n];apply mult;apply mult;exact determinant_unitary ..
  · exact determinant_unitary .. 
  · exact determinant_unitary ..

theorem face_endpoint_determinant (r : ℤ) (g : Deck) (y : ℝ) (i : Fin 3) :
    (faceMatrix r g y i).det=circle (detLog g y) := by
  have z (k : ℤ) : circle ((k:ℝ)/3)^3=1 := by
    rw [show ∀a:ℂ,a^3=a*a*a by intro a;ring,←circle_add,←circle_add,
      show (k:ℝ)/3+k/3+k/3=k by ring,BundleDeterminantLift.circle_int]
  fin_cases i
  · change (circle ((r:ℝ)*g.s/3) • neutralWord g y).det=_
    have n : neutralWord g y=circle ((g.s:ℝ)/3) • determinantWord g y 0 := by
      rw [circle_root];unfold neutralWord determinantWord bareWord;rw [smul_comm];rfl
    rw [n,det_smul,det_smul,Fintype.card_fin,←Int.cast_mul,z,z,one_mul,one_mul,determinant_equal]
  · exact determinant_equal .. 
  · exact determinant_equal ..

def cylinderGauge (r s : ℝ) : ℂ := circle (-r*s/3)

theorem electric_face_trivialization (r s : ℝ) (g : Deck) (y : ℝ) :
    cylinderGauge r (g.s+s) • faceMatrix r g y 0=cylinderGauge r s • faceMatrix 0 g y 0 := by
  change circle _ • (circle _ • neutralWord _ _)=circle _ • (circle _ • neutralWord _ _)
  simp only [smul_smul,←circle_add];congr 2;ring

/-- The scalar connection coefficients are written in turns, so a gauge
with real log f changes the connection by df. -/
def potential (r : ℝ) (i : Fin 3) (p v : Point) := -p 0*v 1/3-(if i=0 then r else 0)*v 2/3
def tangent (g : Deck) (v : Point) : Point := ![sign g.s*v 0,sign g.s*v 1,v 2]

theorem connection_gluing (r : ℝ) (i : Fin 3) (g : Deck) (p v : Point) :
    potential r i (act g p) (tangent g v)-potential r i p v=
      deriv (fun t=>detLog g (p 1+t*v 1)/3) 0 := by
  have der:=((((hasDerivAt_id (0:ℝ)).mul_const (v 1)).const_add (p 1)).const_mul (-((g.u*sign g.s:ℤ):ℝ))).div_const 3
  rw [show deriv (fun t=>detLog g (p 1+t*v 1)/3) 0= _ from der.deriv]
  have sq : (sign g.s:ℝ)*(sign g.s:ℝ)=1 := by rw [←Int.cast_mul,sign_sq,Int.cast_one]
  simp [potential,act,tangent];push_cast;linear_combination -(p 0*v 1/3)*sq

def duv (i : Fin 3) := deriv (fun x:ℝ=>potential 0 i ![x,0,0] ![0,1,0]) 0
def drs (i : Fin 3) := deriv (fun r:ℝ=>potential r i 0 ![0,0,1]) 0

theorem cylinder_curvature (i : Fin 3) : duv i= -(1/3:ℝ) ∧ drs i=if i=0 then -(1/3:ℝ) else 0 := by
  have der : deriv (fun t:ℝ=> -(t/3)) 0= -(1/3:ℝ) := ((hasDerivAt_id (0:ℝ)).div_const 3).neg.deriv
  constructor
  · simpa [duv,potential,neg_div] using der
  · by_cases h:i=0
    · simpa [drs,potential,h,neg_div] using der
    · simp [drs,potential,h]

def cylinderDensity : ℝ := (2*(central (duv 1)).trace*(central (drs 1)).trace-
  ∑ i,c2 (central (duv i)) (central (drs i))).re

theorem cylinder_density : cylinderDensity= -(2/3:ℝ) := by
  have c (i : Fin 3) := cylinder_curvature i
  unfold cylinderDensity;simp_rw [BundleDeterminantLift.central_c2]
  norm_num [(c _).1,(c _).2,central,Fin.sum_univ_succ]

/-- Coordinate s counts half-glides. The cross-section for the small
wall has s width one, and its ordinary torus cover has s width two. -/
def cylinderIntegral (w : ℝ) := ∫r in (0:ℝ)..1, ∫x in (0:ℝ)..1, ∫y in (0:ℝ)..1,
  ∫s in (0:ℝ)..w,cylinderDensity

theorem cylinder_periods :
    (↑(cylinderIntegral 1):Turns)=chain mixed ∧
    (↑(cylinderIntegral 2):Turns)=torusCycle mixed := by
  have e (w : ℝ) : cylinderIntegral w= -2*w/3 := by simp [cylinderIntegral,cylinder_density,smul_eq_mul];ring
  rw [e,e,mixed_small,mixed_generic,show -2*1/3=(1/3:ℝ)-1 by ring,show -2*2/3= -(1/3:ℝ)-1 by ring]
  simp [sub_eq_add_neg,AddCircle.coe_add,AddCircle.coe_neg]

end OM5.BundleMapping
