module
public import OM5.BundleFrameBlock

/-! The cubical projector transport in a periodic frame on the explicit
bifundamental matrix block. The trace is normalized on the active SU(3)
factor. This is an ambient matrix calculation. -/
@[expose] public noncomputable section
namespace OM5.BundleFrame.Weyl
open Matrix BundleProjector PhysicalWall
open scoped Matrix Kronecker
set_option backward.isDefEq.respectTransparency false

def weight (k : I₃) : ℂ := ![0,-iu,iu] k
def X (k : I₉) := weight k.1
def Y (k : I₉) := weight (-k.2)

theorem weight_endpoint (a : I₃) : phase (-(weight a)) 1=χ a := by
  have h : phase iu 1=zeta := by simp [phase,iu,κ,zeta];congr 1;ring
  have h' : phase (-iu) 1=zeta^2 := by
    have c := phase_cancel iu 1
    rw [h] at c
    calc _=zeta^3*phase (-iu) 1 := by rw [BundleHolonomy.zeta_root.pow_eq_one,one_mul]
         _=zeta^2*(zeta*phase (-iu) 1) := by ring
         _=_ := by rw [c,mul_one]
  fin_cases a <;> simp [weight,χ,h,h']
  simp [phase]

theorem edge_matrices : diagonal (edgeVector X Y 0)=clockDiagonal ∧
    diagonal (edgeVector X Y 1)=shiftDiagonal ∧ diagonal (edgeVector X Y 2)=(1:Mat I₉) := by
  simp [edgeVector,clockDiagonal,shiftDiagonal,X,Y,weight_endpoint,diagonal_one]

theorem adapted_edge {A B K C : Mat I₃} {E : Mat I₉}
    (original : A*K=K*B) (basisEdge : (K ⊗ₖ C)*basis=basis*E) :
    adapted A*E=E*adapted B := by
  have ee : E=dual*(K ⊗ₖ C)*basis := by
    rw [mul_assoc,basisEdge,←mul_assoc,basis_inverse.1,one_mul]
  rw [adapted,adapted,ee,conjugate_mul,conjugate_mul]
  have h : lifted A*(K ⊗ₖ C)=(K ⊗ₖ C)*lifted B := by
    simp only [lifted,←Matrix.mul_kronecker_mul,one_mul,mul_one,original]
  rw [h]

private theorem shifted (p : Cube) (i : Fin 3) :
    Function.update p i 0+e i=Function.update p i 1 := by
  funext j;by_cases h : j=i
  · subst j;simp [e]
  · simp [e,Function.update_of_ne h,Pi.single_eq_of_ne h]

theorem block_faces (i j : Fin 3) (p : Cube) :
    R transport j (Function.update p i 1)*diagonal (edgeVector X Y i)=
       diagonal (edgeVector X Y i)*R transport j (Function.update p i 0) := by
  rw [←shifted p i]
  simp only [R_adapted]
  fin_cases i
  · change adapted _*diagonal (edgeVector X Y 0)=diagonal (edgeVector X Y 0)*adapted _
    rw [edge_matrices.1]
    apply adapted_edge (C:=clock.map star) _ joint_eigenbasis.1
    rw [neg_mul,mul_neg];apply congrArg Neg.neg;exact coeff_clock .. 
  · change adapted _*diagonal (edgeVector X Y 1)=diagonal (edgeVector X Y 1)*adapted _
    rw [edge_matrices.2.1]
    apply adapted_edge (C:=cycle) _ joint_eigenbasis.2
    rw [neg_mul,mul_neg];apply congrArg Neg.neg
    exact coeff_cycle (Function.update p 1 0) j (by rw [Function.update_self];norm_num)
      (by rw [Function.update_self];norm_num)
  · change adapted _*diagonal (edgeVector X Y 2)=diagonal (edgeVector X Y 2)*adapted _
    rw [edge_matrices.2.2,mul_one,one_mul]
    exact congrArg (fun a : Mat I₃=>adapted (-a)) (coeff_sigma _ j)

def ambientFrame := diagonalFrame X Y transport block_faces

theorem periodic_block (i j : Fin 3) (p : Cube) :
    productR (torusPath X Y) transport j (Function.update p i 1)=
      productR (torusPath X Y) transport j (Function.update p i 0) :=
  periodic_connection ambientFrame i j p

theorem same_block_integral :
    integral (changed (torusPath X Y) transport)=integral (cubic transport) :=
  periodic_integral ambientFrame

def baseTransport : Transport I₃ where
  val := q
  inv := qi
  smooth := wall_transport_smooth 2
  smoothInv := wall_inverse_smooth 1
  mulInv _ := (transport_inverse ..).2
  invMul _ := (transport_inverse ..).1

theorem base_trace (u v σ : ℝ) :
    (-(1:ℂ)/(24*(Real.pi:ℂ)^2))*cubic transport ![u,v,σ]=normalizedTrace u v σ := by
  let p : Cube := ![u,v,σ]
  have eq (i : Fin 3) : R transport i p=adapted (R baseTransport i p) := by
    rw [R_adapted,coeff,neg_neg];rfl
  have right (i : Fin 3) :
      R baseTransport i p=baseTransport.val p*L baseTransport i p*baseTransport.inv p := by
    unfold R L
    rw [←mul_assoc,baseTransport.mulInv,one_mul]
  obtain ⟨du,dv,ds⟩ := coordinate_derivatives u v σ
  have lu : L baseTransport 0 p=logsU u v σ := by
    change Ui u (turn v) σ*coordDeriv 0 q ![u,v,σ]=_
    rw [logsU,wallU_inverse,du]
  have lv : L baseTransport 1 p=logsV u v σ := by
    change Ui u (turn v) σ*coordDeriv 1 q ![u,v,σ]=_
    rw [logsV,wallU_inverse,dv]
  have ls : L baseTransport 2 p=logsSigma u v σ := by
    change Ui u (turn v) σ*coordDeriv 2 q ![u,v,σ]=_
    rw [logsSigma,wallU_inverse,ds]
  change _*tr3 (R transport 2 p) (R transport 0 p) (R transport 1 p)=_
  simp only [eq,adapted_cubic]
  simp only [right,tr3_conjugate,lu,lv,ls]
  unfold normalizedTrace tr3 comm;ring

/-- The periodic ordinary cube integral with the trace normalized on the
active SU(3) factor. The unscaled 9-dimensional trace has index three. -/
theorem normalized_periodic :
    (-(1:ℂ)/(24*(Real.pi:ℂ)^2))*integral (changed (torusPath X Y) transport)= -1/3 := by
  rw [same_block_integral,integral]
  have real (u v σ : ℝ) : normalizedTrace u v σ=(density u v σ:ℂ) := by
    rw [density_computed,trace_computed];push_cast;ring
  simp_rw [←intervalIntegral.integral_const_mul,base_trace,real,intervalIntegral.integral_ofReal]
  rw [generic_cube]
  push_cast;ring

end OM5.BundleFrame.Weyl
