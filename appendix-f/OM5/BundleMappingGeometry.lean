module
public import OM5.BundleMappingTorus

/-! Identify the six bar simplices with a triangulation of one
oriented fundamental prism of the affine deck action on ℝ³. -/
@[expose] public noncomputable section
namespace OM5.BundleMapping

abbrev Point := Fin 3→ℝ

def act (g : Deck) (p : Point) : Point := ![g.u+sign g.s*p 0,g.v+sign g.s*p 1,g.s+p 2]

theorem act_mul (g h : Deck) (p : Point) : act (g*h) p=act g (act h p) := by
  change act (compose g h) p=_
  funext i; fin_cases i <;> simp [act,compose,sign_add] <;> ring

def prism (r : Point) : Point := ![r 2-r 0,r 2-r 1,-r 2]

def coordinate (p : Point) : Point := ![-p 2-p 0,-p 2-p 1,-p 2]

theorem prism_coordinates (p : Point) : prism (coordinate p)=p ∧ coordinate (prism p)=p := by
  constructor <;> funext i <;> fin_cases i <;> simp [prism,coordinate]

def unitCell (r : Point) := ∀i,r i∈Set.Ico 0 1

/-- Affine points admit a representative in the skew half-open unit
parallelepiped. The height is the mapping-circle coordinate. -/
theorem fundamental_prism (p : Point) :
    ∃ g : Deck, ∃ r : Point,unitCell r ∧ act g (prism r)=p := by
  let n : ℤ := ⌈p 2⌉
  let c : ℝ := (n:ℝ)-p 2
  let t : ℝ := sign n
  let a := c-t*p 0
  let b := c-t*p 1
  let g : Deck := ⟨-sign n*⌊a⌋,-sign n*⌊b⌋,n⟩
  refine ⟨g,![Int.fract a,Int.fract b,c],?_,?_⟩
  · intro i; fin_cases i
    · exact ⟨Int.fract_nonneg _,Int.fract_lt_one _⟩
    · exact ⟨Int.fract_nonneg _,Int.fract_lt_one _⟩
    · exact ⟨sub_nonneg.mpr (Int.le_ceil _),sub_lt_iff_lt_add.mpr (by linarith only [Int.ceil_lt_add_one (p 2)])⟩
  · have s : t*t=1 := by dsimp [t];exact_mod_cast sign_sq n
    funext i;fin_cases i <;> simp [act,prism,g,Int.fract,-Int.self_sub_floor,←show (sign n:ℝ)=t from rfl,a,b,c]
    all_goals ring_nf
    all_goals rw [show ((sign n:ℝ)^2)=1 by exact (sq t).trans s,one_mul]

private theorem integer_eq {u v : ℤ} {a b : ℝ} (ha : a∈Set.Ico 0 1) (hb : b∈Set.Ico 0 1)
    (e : (u:ℝ)-(v:ℝ)=a-b) : u=v := by
  have upper : (u:ℝ)-(v:ℝ)<1 := by linarith only [ha.2,hb.1,e]
  have lower : -1<(u:ℝ)-(v:ℝ) := by linarith only [ha.1,hb.2,e]
  have one : u-v<1 := by exact_mod_cast upper
  have two : -1<u-v := by exact_mod_cast lower
  omega

theorem fundamental_unique (g h : Deck) (r s : Point) (hr : unitCell r) (hs : unitCell s)
    (e : act g (prism r)=act h (prism s)) : g=h ∧ r=s := by
  have ex := congrFun e 0
  have ey := congrFun e 1
  have ez := congrFun e 2
  simp [act,prism] at ex ey ez
  have z : g.s=h.s := integer_eq (hr 2) (hs 2) (by linarith only [ez])
  rw [z] at ex ey ez
  have rs : r 2=s 2 := by linarith only [ez]
  rw [rs] at ex ey
  have sg : sign h.s=1 ∨ sign h.s= -1 := by unfold sign;split <;> simp
  obtain ⟨xu,yv⟩ : g.u=h.u ∧ g.v=h.v := by
    rcases sg with t|t <;> rw [t] at ex ey <;> push_cast at ex ey
    · exact ⟨integer_eq (hr 0) (hs 0) (by linarith only [ex]),integer_eq (hr 1) (hs 1) (by linarith only [ey])⟩
    · exact ⟨integer_eq (hs 0) (hr 0) (by linarith only [ex]),integer_eq (hs 1) (hr 1) (by linarith only [ey])⟩
  have same : g=h := by cases g;cases h;simp_all
  refine ⟨same,?_⟩
  rw [xu] at ex;rw [yv] at ey
  have xeq : r 0=s 0 := by rcases sg with t|t <;> rw [t] at ex <;> push_cast at ex <;> linarith only [ex]
  have yeq : r 1=s 1 := by rcases sg with t|t <;> rw [t] at ey <;> push_cast at ey <;> linarith only [ey]
  funext i;fin_cases i <;> first | exact xeq | exact yeq | exact rs

def words : Fin 6→Word :=
  ![(x,y,xyTop),(y,x,xyTop),(x,xTop,y),(y,yTop,x),(z,x,y),(z,y,x)]

def order : Fin 6→Fin 3→Fin 3 := ![![0,1,2],![1,0,2],![0,2,1],![1,2,0],![2,1,0],![2,0,1]]

def vertexOrder (i : Fin 6) : Fin 4→Fin 4 :=
  if i<2 then ![0,1,2,3] else if i<4 then ![0,1,3,2] else ![0,3,2,1]

def staircase (i : Fin 6) (j : Fin 4) (a : Fin 3) : ℝ :=
  (if 0<j.val ∧ a=order i 0 then 1 else 0)+(if 1<j.val ∧ a=order i 1 then 1 else 0)+
    (if 2<j.val ∧ a=order i 2 then 1 else 0)

def lifted (i : Fin 6) : Fin 4→Point :=
  let (g,h,k) := words i
  ![0,act g 0,act (g*h) 0,act (g*h*k) 0]

@[simp] private theorem mul_deck (g h : Deck) : g*h=compose g h := rfl

set_option maxRecDepth 8000 in
theorem vertices (i : Fin 6) (j : Fin 4) : lifted i j=prism (staircase i (vertexOrder i j)) := by
  funext a;fin_cases i <;> fin_cases j <;> fin_cases a <;>
    norm_num [lifted,words,prism,act,staircase,vertexOrder,order,mul_deck,compose,sign,x,y,z,xTop,yTop,xyTop]

def orientation : Fin 6→ℝ := ![-1,1,-1,1,-1,1]

theorem oriented_volume (i : Fin 6) :
    orientation i*(Matrix.det (Matrix.of fun a j : Fin 3=>lifted i j.succ a-lifted i 0 a))=1 := by
  rw [Matrix.det_fin_three]
  simp only [Matrix.of_apply]
  simp_rw [vertices]
  fin_cases i <;> norm_num [Matrix.det_fin_three,orientation,prism,staircase,order,vertexOrder]

def barycentric (i : Fin 6) (r : Point) : Fin 4→ℝ :=
  let p := order i
  ![1-r (p 0),r (p 0)-r (p 1),r (p 1)-r (p 2),r (p 2)]

theorem combination (i : Fin 6) (r : Point) :
    (∑ j,barycentric i r j)=1 ∧ (∀a,∑j,barycentric i r j*staircase i j a=r a) := by
  constructor
  · simp [barycentric,Fin.sum_univ_succ]
  · intro a;fin_cases i <;> fin_cases a <;> simp [barycentric,staircase,order,Fin.sum_univ_succ] <;> ring

theorem covers (r : Point) (hr : ∀a,r a∈Set.Icc 0 1) :
    ∃i,∀j,0≤barycentric i r j := by
  have args (i : Fin 6) (a : r (order i 1)≤r (order i 0)) (b : r (order i 2)≤r (order i 1)) :
      ∀j,0≤barycentric i r j := by
    intro j;fin_cases j <;> simp [barycentric]
    exacts [(hr _).2,a,b,(hr _).1]
  have u := le_total (r 0) (r 1)
  have v := le_total (r 1) (r 2)
  have w := le_total (r 2) (r 0)
  rcases u with u|u <;> rcases v with v|v <;> rcases w with w|w
  all_goals first | exact ⟨0,args 0 (by assumption) (by assumption)⟩ | exact ⟨1,args 1 (by assumption) (by assumption)⟩ |
    exact ⟨2,args 2 (by assumption) (by assumption)⟩ | exact ⟨3,args 3 (by assumption) (by assumption)⟩ |
    exact ⟨4,args 4 (by assumption) (by assumption)⟩ | exact ⟨5,args 5 (by assumption) (by assumption)⟩

theorem interiors_disjoint (i j : Fin 6) (r : Point) (hi : ∀a,0<barycentric i r a)
    (hj : ∀a,0<barycentric j r a) : i=j := by
  have a := hi 1;have b := hi 2;have c := hj 1;have d := hj 2
  fin_cases i <;> fin_cases j <;> first | rfl | simp [barycentric,order] at a b c d; linarith

end OM5.BundleMapping
