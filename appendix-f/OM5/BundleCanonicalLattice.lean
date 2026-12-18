module
public import Mathlib.Algebra.BigOperators.ModEq
public import OM5.BundleChernLevel
public import OM5.BundleFrameLevelConjugacy

/-! Uniqueness and integrality of the basic invariant quadratic form on
the full E8 cocharacter lattice. Coordinates in the root list are doubled.
No classification of symmetric forms or simple Lie groups is assumed. -/
@[expose] public noncomputable section
namespace OM5.BundleCanonical.Lattice
open WallColour BundleLevel
abbrev V := Fin 8→ℝ
abbrev Form := Fin 8→Fin 8→ℝ

def std (i : Fin 8) : V := fun j=>if j=i then 1 else 0
def pair (B : Form) (x y : V) := ∑i,∑j,x i*y j*B i j
def dot (x y : V) := ∑i,x i*y i
def coords (r : Coord) : V := fun i=>(r i:ℝ)/2

def reflection (r : Coord) (x : V) : V := fun i=>x i-dot x (coords r)*coords r i
def invariant (B : Form) := ∀r∈roots,∀x y,pair B (reflection r x) (reflection r y)=pair B x y

def standard : Form := fun i j=>if i=j then 1 else 0

theorem standard_pair (x y : V) : pair standard x y=dot x y := by
  simp [pair,standard,mul_ite,dot]

private theorem on_axes (B : Form) (a b : Fin 8) : pair B (std a) (std b)=B a b := by
  simp [pair,std,ite_mul,mul_ite]
private theorem neg_left (B : Form) (v w : V) : pair B (-v) w= -pair B v w := by
  simp [pair]

set_option maxRecDepth 15000 in
private theorem roots_pair : ∀a b : Fin 8,a≠b→∀p q : Bool,pairRoot a b p q∈roots := by decide +kernel

private theorem pair_axis (a b : Fin 8) (p q : Bool) (i j : Fin 8) :
    reflection (pairRoot a b p q) (std i) j=
      std i j-coords (pairRoot a b p q) i*coords (pairRoot a b p q) j := by
  simp [reflection,dot,std,ite_mul]

private theorem exchange_axis {a b : Fin 8} (ab : a≠b) :
    reflection (pairRoot a b false true) (std a)=std b ∧
    reflection (pairRoot a b false false) (std a)= -std b := by
  constructor <;> funext i <;> rw [pair_axis]
  all_goals
    by_cases A : i=a <;> by_cases B : i=b <;>
      simp_all [coords,std,pairRoot,WallColour.sign,Ne.symm ab] <;> norm_num

private theorem keep_axis {a b k : Fin 8} (ka : k≠a) (kb : k≠b) (q : Bool) :
    reflection (pairRoot a b false q) (std k)=std k := by
  funext i;rw [pair_axis];simp [coords,pairRoot,ka,kb]

/-- The 240 Weyl reflections leave only the scalar dot product.
Already the D8 subset permutes axes and changes two signs at once. -/
theorem scalar_form (B : Form) (h : invariant B) : ∀i j, B i j=B 0 0*standard i j := by
  intro i j
  by_cases eq : i=j
  · subst j
    simp only [standard,ite_true,mul_one]
    by_cases z : i=0
    · rw [z]
    · have e:=h (pairRoot i 0 false true) (roots_pair i 0 z false true) (std i) (std i)
      simpa only [(exchange_axis z).1,on_axes] using e.symm
  · obtain ⟨k,ki,kj⟩ := (show ∀a b:Fin 8,∃c:Fin 8,c≠a ∧ c≠b by decide) i j
    have n:=h (pairRoot i k false false) (roots_pair i k ki.symm false false) (std i) (std j)
    have p:=h (pairRoot i k false true) (roots_pair i k ki.symm false true) (std i) (std j)
    rw [(exchange_axis ki.symm).2,keep_axis (Ne.symm eq) kj.symm,neg_left,on_axes,on_axes] at n
    rw [(exchange_axis ki.symm).1,keep_axis (Ne.symm eq) kj.symm,on_axes,on_axes] at p
    simp only [standard,eq,ite_false,mul_zero];linarith

/-- The full cocharacter lattice in doubled integer coordinates. -/
def inE8 (r : Coord) := (∀i,r i%2=r 0%2) ∧ (∑i,r i)%4=0
def integral (B : Form) := ∀r,inE8 r→∃n:ℤ,pair B (coords r) (coords r)/2=n

def charge (r : Coord) : ℤ := (∑i,r i^2)/8

private theorem sum_squares (r : Coord) (h : inE8 r) : (∑i,r i^2)%8=0 := by
  have v (i : Fin 8) : (r i^2)%8=if r 0%2=0 then (2*r i)%8 else 1 := by
    have q:=h.1 i
    have t : (r i)^2%8=((r i%8)*(r i%8))%8 := by rw [sq,←Int.mul_emod]
    rw [t]
    have pos : 0≤r i%8 := Int.emod_nonneg _ (by decide)
    have bound : r i%8<8 := Int.emod_lt_of_pos _ (by decide)
    have dbl : (2*r i)%8=(2*(r i%8))%8 := by omega
    rw [dbl];interval_cases e : r i%8 <;> simp_all <;> omega
  by_cases p : r 0%2=0
  · have e (i : Fin 8) : r i^2 ≡ 2*r i [ZMOD 8] := by change _%8=_%8;simpa only [p,ite_true] using v i
    have z:=Int.ModEq.sum (s:=Finset.univ) (fun i _=>e i)
    rw [←Finset.mul_sum] at z
    have d:=h.2;change _%8=_%8 at z;omega
  · have e (i : Fin 8) : r i^2 ≡ 1 [ZMOD 8] := by change _%8=1;simpa only [p,ite_false] using v i
    have z:=Int.ModEq.sum (s:=Finset.univ) (fun i _=>e i)
    simpa [Int.ModEq] using z

theorem basic_charge (r : Coord) (h : inE8 r) : pair standard (coords r) (coords r)/2=(charge r:ℝ) := by
  rw [standard_pair]
  have d : 8*charge r=∑i,r i^2 := by have v:=sum_squares r h;unfold charge;omega
  have v : (8:ℝ)*(charge r:ℝ)=∑i,(r i:ℝ)^2 := by exact_mod_cast d
  have p : dot (coords r) (coords r)=(∑i,(r i:ℝ)^2)/4 := by
    simp only [dot,coords,Finset.sum_div]
    apply Finset.sum_congr rfl;intro i _;ring
  rw [p];linarith

set_option maxRecDepth 18000 in
private theorem root_norm : ∀r∈roots,(∑i,r i^2)=8 := by decide +kernel

theorem basic_reflections : invariant standard := by
  intro r hr x y
  have norm : dot (coords r) (coords r)=2 := by
    have v : (∑i,(r i:ℝ)^2)=8 := by exact_mod_cast root_norm r hr
    unfold dot coords;simp_rw [show ∀t:ℝ,(t/2)*(t/2)=t^2/4 by intro t;ring]
    rw [←Finset.sum_div,v];norm_num
  rw [standard_pair,standard_pair]
  change (∑i,(x i-dot x (coords r)*coords r i)*(y i-dot y (coords r)*coords r i))=dot x y
  have e (i : Fin 8) : (x i-dot x (coords r)*coords r i)*(y i-dot y (coords r)*coords r i)=
      x i*y i-dot x (coords r)*(y i*coords r i)-dot y (coords r)*(x i*coords r i)+
      (dot x (coords r)*dot y (coords r))*(coords r i*coords r i) := by ring
  simp only [e,Finset.sum_add_distrib,Finset.sum_sub_distrib,←Finset.mul_sum]
  change dot x y-dot x (coords r)*dot y (coords r)-dot y (coords r)*dot x (coords r)+
    (dot x (coords r)*dot y (coords r))*dot (coords r) (coords r)=dot x y
  rw [norm]
  ring

theorem primitive : invariant standard ∧ integral standard ∧ ∃r,inE8 r ∧ charge r=1 :=
  ⟨basic_reflections,fun r h=>⟨charge r,basic_charge r h⟩,pairRoot 0 1 false true,by unfold inE8;decide,by decide⟩

theorem roots_integral : ∀r∈roots,inE8 r := by
  unfold inE8;decide +kernel

theorem unit_roots (r : Coord) (hr : r∈roots) : charge r=1 := by
  unfold charge;rw [root_norm r hr];decide

/-- The parity and total-sum conditions define an additive subgroup. -/
def cocharacters : AddSubgroup Coord where
  carrier := inE8
  zero_mem' := by change inE8 0;unfold inE8;simp
  add_mem' := by
    intro r s hr hs
    refine ⟨fun i=>?_,?_⟩
    · have a:=hr.1 i;have b:=hs.1 i
      simp only [Pi.add_apply];omega
    · have a:=hr.2;have b:=hs.2
      simp only [Pi.add_apply,Finset.sum_add_distrib];omega
  neg_mem' := by
    intro r hr
    refine ⟨fun i=>?_,?_⟩
    · have a:=hr.1 i;simp only [Pi.neg_apply];omega
    · have a:=hr.2;simp only [Pi.neg_apply,Finset.sum_neg_distrib];omega

theorem bilinear_div (r s : Coord) (hr : inE8 r) (hs : inE8 s) : 4∣∑i,r i*s i := by
  have z:=sum_squares (r+s) (cocharacters.add_mem hr hs)
  have x:=sum_squares r hr
  have y:=sum_squares s hs
  have E (i : Fin 8) : ((r+s) i)^2=r i^2+s i^2+2*(r i*s i) := by simp [Pi.add_apply];ring
  simp only [E,Finset.sum_add_distrib,←Finset.mul_sum] at z
  omega

/-- Every root reflection acts on the full cocharacter lattice with
exactly its reflection in the Euclidean root model. -/
theorem reflection_lattice (a : Coord) (ha : a∈roots) (r : Coord) (hr : inE8 r) :
    ∃s:Coord,inE8 s ∧ coords s=reflection a (coords r) := by
  obtain ⟨k,hk⟩:=bilinear_div r a hr (roots_integral a ha)
  have d : dot (coords r) (coords a)=(k:ℝ) := by
    have H : (∑i,(r i:ℝ)*(a i:ℝ))=4*(k:ℝ) := by exact_mod_cast hk
    unfold dot coords
    simp_rw [show ∀x y:ℝ,(x/2)*(y/2)=(x*y)/4 by intros;ring]
    rw [←Finset.sum_div,H];ring
  refine ⟨r-k • a,cocharacters.sub_mem hr (cocharacters.zsmul_mem (roots_integral a ha) k),?_⟩
  funext i;simp [coords,reflection,d,Pi.sub_apply,Pi.smul_apply,zsmul_eq_mul];ring

/-- Every Weyl-invariant real bilinear form that is integral at quadratic
level on the full cocharacter lattice is an integer multiple of the basic
form. Roots have unit basic charge. -/
theorem integer_levels (B : Form) (h : invariant B) (integ : integral B) :
    ∃n:ℤ,∀i j,B i j=(n:ℝ)*standard i j := by
  have scalar:=scalar_form B h
  obtain ⟨r,hr,c⟩:=primitive.2.2
  obtain ⟨n,hn⟩:=integ r hr
  have value : pair B (coords r) (coords r)=B 0 0*pair standard (coords r) (coords r) := by
    unfold pair;simp only [Finset.mul_sum]
    apply Finset.sum_congr rfl;intro i _;apply Finset.sum_congr rfl;intro j _
    conv_lhs => rw [scalar i j]
    ring
  have one:=basic_charge r hr;rw [c] at one
  have eq : B 0 0=(n:ℝ) := by
    rw [value,mul_div_assoc,one] at hn
    simpa using hn
  exact ⟨n,fun i j=>(scalar i j).trans (by rw [eq])⟩

theorem unit_normalization (B : Form) (weyl : invariant B) (r : Coord) (hr : r∈roots)
    (unit : pair B (coords r) (coords r)/2=1) : B=standard := by
  have val : pair B (coords r) (coords r)=B 0 0*pair standard (coords r) (coords r) := by
    unfold pair;simp only [Finset.mul_sum]
    apply Finset.sum_congr rfl;intro i _;apply Finset.sum_congr rfl;intro j _
    conv_lhs => rw [scalar_form B weyl i j]
    ring
  have q:=basic_charge r (roots_integral r hr)
  rw [unit_roots r hr] at q
  rw [val,mul_div_assoc,q] at unit
  have one : B 0 0=1 := by simpa using unit
  funext i j;rw [scalar_form B weyl i j,one,one_mul]

/-- Same bilinear normalization as the explicit 240-root sum used in
the wall CS density. -/
theorem trace_basic (x y : V) : adjointTrace x y/2=pair standard x y := by
  rw [trace_normalization,standard_pair];unfold dot;ring

/-- Equal determinants and the common scalar quotient are the only
inputs here. The primitive quadratic form, restricted to the H Cartan,
is literally the same Chern polynomial as on the unitary lift. -/
theorem chern_restriction (t : Fin 3→Fin 3→ℝ) (d : ℝ) (det : ∀i,∑j,t i j=d) :
    let h : BundleFrame.Level.HCartan := fun i j=>t i j-d/3
    let v := BundleFrame.Level.embedCartan (fun i=>h i 0) (fun i=> -h i 2)
    pair standard v v/2=d^2-∑i,(t i 0*t i 1+t i 0*t i 2+t i 1*t i 2) := by
  intro h v
  let s := fun i=>h i 0
  let u := fun i=> -h i 2
  have tr (i : Fin 3) : ∑j,h i j=0 := by
    have e:=det i
    simp only [h,Fin.sum_univ_three] at *;linarith
  have cart:=BundleFrame.Level.cartan_exhausts h tr
  have norm:=BundleFrame.Level.e8_normalization s u s u
  rw [BundleFrame.Level.trace27_fundamental] at norm
  change (6*∑i,∑j,BundleFrame.Level.cartan s u i j*BundleFrame.Level.cartan s u i j)/6=
    adjointTrace v v/2 at norm
  change BundleFrame.Level.cartan s u=h at cart
  rw [cart,trace_basic] at norm
  have row (i : Fin 3) : (∑j,h i j*h i j)/2=d^2/3-(t i 0*t i 1+t i 0*t i 2+t i 1*t i 2) := by
    have e:=det i
    simp only [h,Fin.sum_univ_three] at e ⊢
    rw [←e];ring
  rw [←norm]
  simp only [Fin.sum_univ_three] at row ⊢
  linarith [row 0,row 1,row 2]

end OM5.BundleCanonical.Lattice
