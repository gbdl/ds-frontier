module
public import OM5.BundleRelativeCollar

/-! Integer translations of shifted relative differential cocycle data on
the lifted singular chain model. Both the affine volume curvature and its
collar-fixed representative are given; the latter translates no component
on a prescribed wall or source collar. -/
@[expose] public noncomputable section
namespace OM5.BundleRelative
open ModeInventory BundleFlux
open scoped Classical

theorem cob_zero_twice (a : Vertices 3→ℝ) (w : Vertices 5) : cob (cob a) w=0 := by
  have faces (i : Fin 6) (j : Fin 5) : face (face w i) j =
      ![w (i.succAbove (j.succAbove 0)),w (i.succAbove (j.succAbove 1)),
        w (i.succAbove (j.succAbove 2)),w (i.succAbove (j.succAbove 3))] := by
    funext k;fin_cases k <;> rfl
  simp [cob,faces,Fin.sum_univ_succ,Fin.succAbove,Fin.succ]
  ring

def defectPrimitive (w : Vertices 3) := primitive w+8*volumeCorrection w

theorem sign_primitive (g : Generator) (w : Vertices 3) : defectPrimitive (coverMap g ∘ w)=
    signed (cParity g) (defectPrimitive w) := by
  simp only [defectPrimitive,primitive_glue,shuffle_glue]
  cases cParity g <;> simp [signed] <;> ring

theorem deck_primitive (j : Fin 7→ℤ) (w : Vertices 3) :
    defectPrimitive (deck j ∘ w)=defectPrimitive w := by simp [defectPrimitive,primitive_deck,shuffle_deck]

def zPrimitive (w : Vertices 3) : ℝ := -(realEdge 0 (w 0) (w 1)*realEdge 1 (w 1) (w 2)*
  realEdge 2 (w 2) (w 3)*(flatten (w 3 6)-w 3 6))

theorem collar_real_cup (w : Vertices 4) : realCup (collarMap ∘ w)-realCup w=cob zPrimitive w := by
  simp [cob,face,zPrimitive,realCup,collarMap,realEdge,transverseAxes,Function.update,
    Fin.sum_univ_succ,Fin.succAbove,Fin.succ,Function.comp]
  ring

/-- Collar flattening changes the homogeneous curvature by an explicit
coboundary. Its restriction has the requested homogeneous period class. -/
def collarCorrection (w : Vertices 3) :=
  zPrimitive w-volumeCorrection (collarMap ∘ w)+volumeCorrection w

theorem cohomologous_curvature (w : Vertices 4) :
    volumeOn (collarMap ∘ w)-volumeOn w=cob collarCorrection w := by
  have h:=collar_real_cup w
  rw [volume_cob,volume_cob] at h
  unfold cob at *
  simp only [collarCorrection,mul_add,mul_sub,Finset.sum_add_distrib,Finset.sum_sub_distrib]
  have e (i : Fin 5) : face (collarMap ∘ w) i = collarMap ∘ face w i := rfl
  simp_rw [e] at h
  linarith only [h]

abbrev SC (n : ℕ) (A : Type*) := Simplex n → A
def ds {n : ℕ} {A : Type*} [Ring A] (a : SC n A) (s : Simplex (n+1)) : A :=
  ∑i : Fin (n+2),(-1:A)^i.val * a (boundaryFace s i)

def collared {n : ℕ} (s : Simplex n) : Vertices n := collarMap ∘ vertices s

theorem collarFace {n : ℕ} (s : Simplex (n+1)) (i : Fin (n+2)) :
    collared (boundaryFace s i)=face (collared s) i :=
  congrArg (collarMap ∘ ·) (face_vertices s i)

theorem collared_ds {n : ℕ} {A : Type*} [Ring A] (a : Vertices n→A) (s : Simplex (n+1)) :
    ds (fun t=>a (collared t)) s=cob a (collared s) := by simp only [ds,collarFace,cob]

structure DifferentialData where
  characteristic : SC 4 ℤ
  potential : SC 3 ℝ
  curvature : SC 4 ℝ

/-- A degree four shifted differential cochain has given obstruction,
real shift, and source. Their values do not need to be zero. -/
def HasDefects (B : DifferentialData) (o : SC 5 ℤ) (shift : SC 4 ℝ) (source : SC 5 ℝ) : Prop :=
  (∀s, ds B.characteristic s=o s) ∧
  (∀s,ds B.potential s-B.curvature s+(B.characteristic s:ℝ)=shift s) ∧
  (∀s,ds B.curvature s=source s)

def unitShift : DifferentialData where
  characteristic s := integerClass (collared s)
  potential s := -defectPrimitive (collared s)
  curvature s := 8*volumeOn (collared s)

theorem volume_closed (w : Vertices 5) : cob (fun v=>8*volumeOn v) w=0 := by
  have h : ∀v,8*volumeOn v=(integerClass v:ℝ)-cob defectPrimitive v := by
    intro v;have e:=volume_comparison v;change _ = _ + cob defectPrimitive v at e;linarith
  simp only [cob,h,mul_sub,Finset.sum_sub_distrib]
  have c : (∑i : Fin 6,(-1:ℝ)^i.val*(integerClass (face w i):ℝ))=0 := by
    exact_mod_cast closed w
  simp only [c,zero_sub,neg_eq_zero]
  exact cob_zero_twice defectPrimitive w

theorem unit_defects : HasDefects unitShift (fun _=>0) (fun _=>0) (fun _=>0) := by
  refine ⟨fun s=>?_,fun s=>?_,fun s=>?_⟩
  · exact (collared_ds integerClass s).trans (closed _)
  · change ds (fun t=> -defectPrimitive (collared t)) s-8*volumeOn (collared s)+(integerClass (collared s):ℝ)=0
    rw [collared_ds (fun w=> -defectPrimitive w)]
    have e:=volume_comparison (collared s)
    change _=_+cob defectPrimitive _ at e
    simp only [cob,mul_neg,Finset.sum_neg_distrib] at *
    linarith only [e]
  · exact (collared_ds (fun w=>8*volumeOn w) s).trans (volume_closed _)

def translate (k : ℤ) (B : DifferentialData) : DifferentialData where
  characteristic s:=B.characteristic s+k*unitShift.characteristic s
  potential s:=B.potential s+(k:ℝ)*unitShift.potential s
  curvature s:=B.curvature s+(k:ℝ)*unitShift.curvature s

theorem ds_translate {n : ℕ} {R : Type*} [CommRing R] (k : R) (a b : SC n R) (s : Simplex (n+1)) :
    ds (fun u=>a u+k*b u) s=ds a s+k*ds b s := by
  simp only [ds,mul_add,Finset.sum_add_distrib,Finset.mul_sum]
  congr 1
  apply Finset.sum_congr rfl;intro i _;ring

theorem preserves_shift {B : DifferentialData} {o shift source} (h : HasDefects B o shift source)
    (k : ℤ) : HasDefects (translate k B) o shift source := by
  obtain ⟨ho,hr,hs⟩:=h
  obtain ⟨u,v,d⟩:=unit_defects
  refine ⟨fun s=>?_,fun s=>?_,fun s=>?_⟩
  · simp [translate,ds_translate,u,ho]
  · simp only [translate,ds_translate,Int.cast_add,Int.cast_mul]
    linear_combination hr s + (k:ℝ)*v s
  · simp [translate,ds_translate,d,hs]

theorem action_add (j k : ℤ) (B : DifferentialData) : translate j (translate k B)=translate (j+k) B := by
  cases B
  unfold translate
  congr 1 <;> funext s <;> simp [translate,Int.cast_add] <;> ring

theorem unit_on_band {n : ℕ} (s : Simplex n) (h : inBand s) :
    ∃ k : ℤ, ∀i, collared s i 6=(k:ℝ)/4 := by
  obtain ⟨k,h⟩:=h
  exact ⟨k,fun i=>by simpa [collared,collarMap,vertices] using flatten_band k (h (.single i))⟩

theorem unchanged_on_collars (k : ℤ) (B : DifferentialData) :
    (∀s : Simplex 4,inBand s → (translate k B).characteristic s=B.characteristic s ∧
       (translate k B).curvature s=B.curvature s) ∧
    (∀s : Simplex 3,inBand s → (translate k B).potential s=B.potential s) := by
  constructor
  · intro s hs;obtain ⟨j,h⟩:=unit_on_band s hs
    have zeroI := supported_away j (collared s) (fun i=>by simp [nearPlane,h])
    have same (i i' : Fin 5) : delta (collared s i) (collared s i') 3=0 := by
      change collared s i' 6-collared s i 6=0
      rw [h i',h i,sub_self]
    have D : volumeOn (collared s)=0 := by
      unfold volumeOn jac
      rw [Matrix.det_eq_zero_of_row_eq_zero 3]
      · simp
      · intro i;fin_cases i <;> exact same _ _
    simp [translate,unitShift,zeroI,D]
  · intro s hs;obtain ⟨j,h⟩:=unit_on_band s hs
    have same (i : Fin 4) : collared s i 6=collared s 0 6 := (h i).trans (h 0).symm
    simp [translate,unitShift,defectPrimitive,relative_primitive j _ h,shuffle_relative _ same]

end OM5.BundleRelative
