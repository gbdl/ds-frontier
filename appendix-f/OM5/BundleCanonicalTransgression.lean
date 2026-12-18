module
public import OM5.BundleCanonicalFinite

/-! On a finite holonomy group there is a unique flat differential
cohomology class with a given integral characteristic class. In the
inhomogeneous bar model this is the inverse integral Bockstein, given
by an explicit averaging homotopy. We apply it to the wall cocycle and
prove invariance of its two periods under cohomology and conjugation. -/
@[expose] public noncomputable section
namespace OM5.BundleCanonical
open BundleMapping
set_option backward.isDefEq.respectTransparency false

section Cochains
variable {G A : Type*} [Group G] [AddCommGroup A]

def δ₂ (B : G→G→A) (g h k : G) := B h k-B (g*h) k+B g (h*k)-B g h
def δ₃ (C : G→G→G→A) (g h k l : G) := C h k l-C (g*h) k l+C g (h*k) l-C g h (k*l)+C g h k
def δ₄ (K : G→G→G→G→A) (a b c d e : G) :=
  K b c d e-K (a*b) c d e+K a (b*c) d e-K a b (c*d) e+K a b c (d*e)-K a b c d

theorem complex (C : G→G→G→A) (a b c d e : G) : δ₄ (δ₃ C) a b c d e=0 := by
  simp only [δ₄,δ₃,mul_assoc];abel

end Cochains

section Averaging
variable {G : Type*} [Group G] [Fintype G]

def average (f : G→ℝ) := (∑x,f x)/(Fintype.card G:ℝ)

private theorem average_sub (f h : G→ℝ) :
    average (fun x=>f x-h x)=average f-average h := by simp [average,Finset.sum_sub_distrib,sub_div]
private theorem average_add (f h : G→ℝ) :
    average (fun x=>f x+h x)=average f+average h := by simp [average,Finset.sum_add_distrib,add_div]
private theorem average_const (a : ℝ) : average (fun _:G=>a)=a := by
  simp [average,nsmul_eq_mul,ne_of_gt (Nat.cast_pos.mpr (Fintype.card_pos (α:=G)) : (0:ℝ)<Fintype.card G)]
private theorem average_shift (f : G→ℝ) (g : G) : average (fun x=>f (x*g))=average f := by
  unfold average;congr 1;exact Equiv.sum_comp (Equiv.mulRight g) f

/-- Primitive for any real degree-three cocycle. -/
theorem exact_three (C : G→G→G→ℝ) (closed : ∀a b c d,δ₃ C a b c d=0) (g h k : G) :
    C g h k=δ₂ (fun a b=>average (fun x=>C x a b)) g h k := by
  have d (x : G) : C g h k=C (x*g) h k-C x (g*h) k+C x g (h*k)-C x g h := by
    have e:=closed x g h k;unfold δ₃ at e;linarith
  have e:=congrArg (average (G:=G)) (funext d)
  simpa only [average_const,average_sub,average_add,average_shift (fun x=>C x h k) g,δ₂] using e

def primitive (K : G→G→G→G→ℤ) (g h k : G) := average (fun x=>(K x g h k:ℝ))
def transgress (K : G→G→G→G→ℤ) (g h k : G) : Turns := ↑(primitive K g h k)

theorem primitive_defect (K : G→G→G→G→ℤ) (closed : ∀a b c d e,δ₄ K a b c d e=0) (g h k l : G) :
    δ₃ (primitive K) g h k l=(K g h k l:ℝ) := by
  have d (x : G) : (K g h k l:ℝ)=K (x*g) h k l-(K x (g*h) k l:ℝ)+K x g (h*k) l-K x g h (k*l)+K x g h k := by
    have e:=closed x g h k l;unfold δ₄ at e
    exact_mod_cast (show K g h k l=K (x*g) h k l-K x (g*h) k l+K x g (h*k) l-K x g h (k*l)+K x g h k by omega)
  have e:=congrArg (average (G:=G)) (funext d)
  simpa only [average_const,average_add,average_sub,average_shift (fun x=>(K x h k l:ℝ)) g,δ₃,primitive] using e.symm

theorem transgress_closed (K : G→G→G→G→ℤ) (closed : ∀a b c d e,δ₄ K a b c d e=0)
    (g h k l : G) : δ₃ (transgress K) g h k l=0 := by
  change δ₃ (fun a b c=>toTurns (primitive K a b c)) g h k l=0
  simp only [δ₃,←map_add,←map_sub]
  change toTurns (δ₃ (primitive K) g h k l)=0
  rw [primitive_defect K closed];change (↑((K g h k l:ℤ):ℝ):Turns)=0;simp

/-- The integer cochain J allows cohomologous integral representatives.
The real logarithm R can be any logarithm of any flat cocycle with that
characteristic class. The output is equality up to a bar coboundary. -/
theorem unique_flat (K : G→G→G→G→ℤ) (closed : ∀a b c d e,δ₄ K a b c d e=0)
    (R : G→G→G→ℝ) (J : G→G→G→ℤ)
    (characteristic : ∀a b c d,δ₃ R a b c d=(K a b c d:ℝ)+(δ₃ J a b c d:ℤ)) :
    ∃B : G→G→Turns, ∀g h k,(↑(R g h k):Turns)=transgress K g h k+δ₂ B g h k := by
  let W (g h k : G) := R g h k-primitive K g h k-(J g h k:ℝ)
  have w (a b c d : G) : δ₃ W a b c d=0 := by
    have e:=primitive_defect K closed a b c d
    have f:=characteristic a b c d
    unfold δ₃ at e f ⊢;dsimp only [W];push_cast at f;linarith
  let b (g h : G) := average (fun x=>W x g h)
  refine ⟨fun g h=>toTurns (b g h),?_⟩
  intro g h k
  have v : W g h k=δ₂ b g h k := exact_three W w .. 
  have p : R g h k=primitive K g h k+δ₂ b g h k+(J g h k:ℝ) := by dsimp only [W] at v;linarith
  change toTurns (R g h k)=toTurns (primitive K g h k)+_
  rw [p];simp only [map_add,δ₂,map_sub]
  have zero : toTurns (J g h k:ℝ)=0 := by change (↑((J g h k:ℤ):ℝ):Turns)=0;simp
  rw [zero,add_zero]

end Averaging

/- Changing the base frame conjugates all returns. The chain homotopy
for inner automorphisms is explicit; no assumption that the conjugator
lies in the image of the holonomy representation is required. -/
section Conjugation
variable {G A : Type*} [Group G] [AddCommGroup A]
def conjugate (u g : G) := u*g*u⁻¹
def prism (C : G→G→G→A) (u g h : G) := C u g h-C (conjugate u g) u h+C (conjugate u g) (conjugate u h) u

theorem conjugate_difference (C : G→G→G→A) (closed : ∀a b c d,δ₃ C a b c d=0)
    (u g h k : G) :
    C g h k-C (conjugate u g) (conjugate u h) (conjugate u k)=δ₂ (prism C u) g h k := by
  have m (a b : G) : conjugate u (a*b)=conjugate u a*conjugate u b := by simp [conjugate,mul_assoc]
  have s (a : G) : conjugate u a*u=u*a := by simp [conjugate,mul_assoc]
  have a:=closed u g h k
  have b:=closed (conjugate u g) u h k
  have c:=closed (conjugate u g) (conjugate u h) u k
  have d:=closed (conjugate u g) (conjugate u h) (conjugate u k) u
  unfold δ₃ at a b c d
  simp only [δ₂,prism,m,s] at *
  abel_nf at a b c d ⊢
  linear_combination (norm := abel) a-b+c-d

end Conjugation

end OM5.BundleCanonical
