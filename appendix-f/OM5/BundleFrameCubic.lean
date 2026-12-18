module
public import OM5.BundleFrameRepresentation

/-! The determinant cubic on three matrices, its polarization, and its
actual Weyl--Fourier coefficients. -/
@[expose] public noncomputable section
namespace OM5.BundleFrame.Cubic
open Matrix Weyl
set_option backward.isDefEq.respectTransparency false
abbrev Trip := Fin 3→Mat I₃
abbrev Index := I₉×I₃

def invariant (x : Trip) := (x 0).det+(x 1).det+(x 2).det-(x 0*x 1*x 2).trace

def detPolar (A B C : Mat I₃) :=
  A.trace*B.trace*C.trace-A.trace*(B*C).trace-B.trace*(A*C).trace-C.trace*(A*B).trace+
    (A*B*C).trace+(A*C*B).trace

def term (A B C : Trip) := (A 0*B 1*C 2).trace

def polarization (A B C : Trip) := (∑i,detPolar (A i) (B i) (C i))-
  (term A B C+term A C B+term B A C+term B C A+term C A B+term C B A)

theorem diagonal_det (A : Mat I₃) : detPolar A A A=6*A.det := by
  simp [detPolar,Matrix.trace,Matrix.mul_apply,det_fin_three,Fin.sum_univ_succ];ring

theorem diagonal_value (x : Trip) : polarization x x x=6*invariant x := by
  simp only [polarization,invariant,diagonal_det,Fin.sum_univ_succ,term]
  simp;ring

private theorem det_scale (x y z : ℂ) (A B C : Mat I₃) :
    detPolar (x • A) (y • B) (z • C)=x*y*z*detPolar A B C := by
  simp only [detPolar,Matrix.trace_smul,Matrix.smul_mul,Matrix.mul_smul,smul_eq_mul];ring

theorem det_add0 (A A' B C : Mat I₃) : detPolar (A+A') B C=detPolar A B C+detPolar A' B C := by
  simp only [detPolar,add_mul,mul_add,trace_add];ring
theorem det_scale0 (a : ℂ) (A B C : Mat I₃) : detPolar (a • A) B C=a*detPolar A B C := by
  simp only [detPolar,Matrix.smul_mul,Matrix.mul_smul,trace_smul,smul_eq_mul];ring
theorem polar_add0 (A A' B C : Trip) : polarization (A+A') B C=polarization A B C+polarization A' B C := by
  simp only [polarization,term,Pi.add_apply,det_add0,Finset.sum_add_distrib,mul_add,add_mul,trace_add];abel
theorem polar_scale0 (a : ℂ) (A B C : Trip) : polarization (a • A) B C=a • polarization A B C := by
  simp only [polarization,term,Pi.smul_apply,det_scale0,Matrix.smul_mul,Matrix.mul_smul,trace_smul,smul_eq_mul,←Finset.mul_sum];ring
theorem det_add1 (A A' B C : Mat I₃) : detPolar B (A+A') C=detPolar B A C+detPolar B A' C := by
  simp only [detPolar,add_mul,mul_add,trace_add];ring
theorem det_scale1 (a : ℂ) (A B C : Mat I₃) : detPolar B (a • A) C=a*detPolar B A C := by
  simp only [detPolar,Matrix.smul_mul,Matrix.mul_smul,trace_smul,smul_eq_mul];ring
theorem polar_add1 (A A' B C : Trip) : polarization B (A+A') C=polarization B A C+polarization B A' C := by
  simp only [polarization,term,Pi.add_apply,det_add1,Finset.sum_add_distrib,mul_add,add_mul,trace_add];abel
theorem polar_scale1 (a : ℂ) (A B C : Trip) : polarization B (a • A) C=a • polarization B A C := by
  simp only [polarization,term,Pi.smul_apply,det_scale1,Matrix.smul_mul,Matrix.mul_smul,trace_smul,smul_eq_mul,←Finset.mul_sum];ring
theorem det_add2 (A A' B C : Mat I₃) : detPolar B C (A+A')=detPolar B C A+detPolar B C A' := by
  simp only [detPolar,add_mul,mul_add,trace_add];ring
theorem det_scale2 (a : ℂ) (A B C : Mat I₃) : detPolar B C (a • A)=a*detPolar B C A := by
  simp only [detPolar,Matrix.smul_mul,Matrix.mul_smul,trace_smul,smul_eq_mul];ring
theorem polar_add2 (A A' B C : Trip) : polarization B C (A+A')=polarization B C A+polarization B C A' := by
  simp only [polarization,term,Pi.add_apply,det_add2,Finset.sum_add_distrib,mul_add,add_mul,trace_add];abel
theorem polar_scale2 (a : ℂ) (A B C : Trip) : polarization B C (a • A)=a • polarization B C A := by
  simp only [polarization,term,Pi.smul_apply,det_scale2,Matrix.smul_mul,Matrix.mul_smul,trace_smul,smul_eq_mul,←Finset.mul_sum];ring

def polarMap : Trip→ₗ[ℂ] Trip→ₗ[ℂ] Trip→ₗ[ℂ] ℂ := by
  let P (A : Trip) := LinearMap.mk₂ ℂ (polarization A) (fun B C D=>polar_add1 B C A D)
    (fun a B C=>polar_scale1 a B A C) (fun B C D=>polar_add2 C D A B) (fun a B C=>polar_scale2 a C A B)
  exact {toFun:=P,map_add' := fun A A' => LinearMap.ext (fun B=>LinearMap.ext (fun C=>polar_add0 A A' B C))
         map_smul' := fun a A=>LinearMap.ext (fun B=>LinearMap.ext (fun C=>polar_scale0 a A B C))}

theorem polarMap_apply (x y z : Trip) : polarMap x y z=polarization x y z := rfl

def W (k : I₉) : Mat I₃ := fun i j=>basis (i,j) k
def E (k : Index) : Trip := fun slot=>χ (slot*k.2) • W k.1
def synth (x : Index→ℂ) : Trip := ∑k, x k • E k

theorem reverse_polar (A B C : Trip) : polarization C B A=polarization A B C := by
  have d (a b c : Mat I₃) : detPolar c b a=detPolar a b c := by
    unfold detPolar
    rw [trace_mul_comm b a,trace_mul_comm c a,trace_mul_comm c b,
      trace_mul_cycle c b a,←trace_mul_cycle a b c]
    ring
  unfold polarization
  have same : (∑i,detPolar (C i) (B i) (A i))=∑i,detPolar (A i) (B i) (C i) :=
    Finset.sum_congr rfl (fun i _=>d _ _ _)
  rw [same];abel

theorem cubic_expansion (x : Index→ℂ) :
    6*invariant (synth x)=∑p,∑q,∑r,x p*x q*x r*polarization (E p) (E q) (E r) := by
  rw [←diagonal_value,←polarMap_apply]
  simp only [synth,map_sum,map_smul,LinearMap.sum_apply,LinearMap.smul_apply,
    Finset.smul_sum,smul_eq_mul,polarMap_apply,Finset.mul_sum,mul_assoc]
  apply Finset.sum_congr rfl;intro a _;apply Finset.sum_congr rfl;intro b _;apply Finset.sum_congr rfl;intro c _
  rw [reverse_polar (E a) (E b) (E c)]

theorem Wmul (k l : I₉) : W k*W l=χ (k.2*l.1) • W (k+l) := by
  rcases k with ⟨a,b⟩;rcases l with ⟨c,d⟩
  ext i j
  simp only [W,basis,Matrix.mul_apply,Matrix.smul_apply,smul_eq_mul,Prod.fst_add,Prod.snd_add,
    sub_eq_iff_eq_add,mul_ite,mul_zero,Finset.sum_ite_eq',Finset.mem_univ,ite_true]
  by_cases e : i=a+c+j
  · subst i
    simp only [add_assoc,ite_true,↓reduceIte,add_right_inj]
    rw [←character_add,←character_add]
    apply congrArg χ;simp only [mul_add,add_mul];ac_rfl
  · have e' : i≠a+(c+j) := by simpa [add_assoc] using e
    simp [e,e']

theorem Wtrace (k : I₉) : (W k).trace=if k=(0,0) then 3 else 0 := by
  rcases k with ⟨a,b⟩
  by_cases h : a=0
  · subst a;simp [W,basis,Matrix.trace,character_sum]
  · simp [W,basis,Matrix.trace,h,Ne.symm h]

def traceOne (k : I₉) : ℂ := if k=(0,0) then 3 else 0
def traceTwo (k l : I₉) := χ (k.2*l.1)*traceOne (k+l)
def traceThree (k l m : I₉) := χ (k.2*l.1+(k.2+l.2)*m.1)*traceOne (k+l+m)

theorem evaluations (k l m : I₉) : (W k*W l).trace=traceTwo k l ∧
    (W k*W l*W m).trace=traceThree k l m := by
  constructor
  · simp only [Wmul,trace_smul,smul_eq_mul,Wtrace,traceOne,traceTwo]
  · simp only [Wmul,Matrix.smul_mul,trace_smul,smul_eq_mul,Wtrace,traceOne,traceThree,character_add,Prod.snd_add,mul_assoc]

def dtrace (k l m : I₉) := traceOne k*traceOne l*traceOne m-traceOne k*traceTwo l m-
  traceOne l*traceTwo k m-traceOne m*traceTwo k l+traceThree k l m+traceThree k m l
def ordered (p q r : Index) := χ (q.2+2*r.2)*traceThree p.1 q.1 r.1

theorem physical_coefficient (p q r : Index) : polarization (E p) (E q) (E r)=
    (if p.2+q.2+r.2=0 then 3 else 0)*dtrace p.1 q.1 r.1-
      (ordered p q r+ordered p r q+ordered q p r+ordered q r p+ordered r p q+ordered r q p) := by
  have d : detPolar (W p.1) (W q.1) (W r.1)=dtrace p.1 q.1 r.1 := by
    have two (a b : I₉) := (evaluations a b r.1).1
    simp only [detPolar,dtrace,←Wtrace,traceOne,two,(evaluations _ _ _).2]
  have t (p q r : Index) : term (E p) (E q) (E r)=ordered p q r := by
    simp only [term,E,zero_mul,one_mul,Matrix.smul_mul,Matrix.mul_smul,trace_smul,smul_eq_mul,
      (evaluations _ _ _).2,ordered,character_add]
    rw [show χ 0=1 from rfl];ring
  have prod (i : I₃) : χ (i*p.2)*χ (i*q.2)*χ (i*r.2)=χ ((p.2+q.2+r.2)*i) := by
    rw [←character_add,←character_add];apply congrArg χ;simp only [add_mul];ac_rfl
  unfold polarization
  simp only [t,E,det_scale,d,prod,←Finset.sum_mul,character_sum]

end OM5.BundleFrame.Cubic
