module
public import OM5.BundleExceptionalTransport
public import OM5.BundleCubicTorus

/-! The two actual 27-dimensional edges of the determinant-cubic
representation match the logarithms in the periodicizing path. -/
@[expose] public noncomputable section
namespace OM5.BundleFrame.Exceptional
open Matrix Weyl Cubic BundleProjector PhysicalWall
open scoped Matrix Kronecker
set_option backward.isDefEq.respectTransparency false

def edge27 (K : Mat I₃) : Mat Index := (K ⊗ₖ conjugate K) ⊗ₖ (1:Mat I₃)

theorem physical_edge (A B K : Mat I₃) (h : A*K=K*B) :
    physical A 0*edge27 K=edge27 K*physical B 0 := by
  unfold physical edge27
  rw [Matrix.kronecker_one,←blockDiagonal_mul,←blockDiagonal_mul]
  congr 1;funext j
  fin_cases j <;> simp [slots,lifted,←Matrix.mul_kronecker_mul,h,conjugate,←Matrix.map_mul]

theorem eigen_edge (K : Mat I₃) (d : I₉→ℂ)
    (h : (K ⊗ₖ conjugate K)*basis=basis*diagonal d) :
    edge27 K*F=F*diagonal (fun k : Index=>d k.1) := by
  have e : (diagonal d) ⊗ₖ (1:Mat I₃)=diagonal (fun k : Index=>d k.1) := by
    rw [←Matrix.diagonal_one,Matrix.diagonal_kronecker_diagonal]
    congr 1;funext k;simp
  rw [←e,edge27,F,←mul_kronecker_mul,←mul_kronecker_mul,h,one_mul,mul_one]

theorem inFrame_edge (A B K : Mat I₃) (d : I₉→ℂ) (h : A*K=K*B)
    (e : (K ⊗ₖ conjugate K)*basis=basis*diagonal d) :
    liftToFrame A 0*diagonal (fun k : Index=>d k.1)=diagonal (fun k : Index=>d k.1)*liftToFrame B 0 := by
  have b := eigen_edge K d e
  have eq : diagonal (fun k : Index=>d k.1)=adapt (edge27 K) := by
    unfold adapt;rw [mul_assoc,b,←mul_assoc,inverse.1,one_mul]
  rw [eq,liftToFrame,liftToFrame,adapt_mul,adapt_mul,physical_edge _ _ _ h]

theorem full_faces (i j : Fin 3) (p : Cube) :
    R fullTransport j (Function.update p i 1)*diagonal (edgeVector BundleCubicWeights.X BundleCubicWeights.Y i)=
      diagonal (edgeVector BundleCubicWeights.X BundleCubicWeights.Y i)*R fullTransport j (Function.update p i 0) := by
  have h : Function.update p i 1=Function.update p i 0+e i := by
    funext k;by_cases h : k=i
    · subst k;simp [e]
    · simp [e,Function.update_of_ne h,Pi.single_eq_of_ne h]
  rw [h,full_log,full_log]
  fin_cases i
  · change liftToFrame _ 0*diagonal (edgeVector BundleCubicWeights.X BundleCubicWeights.Y 0)=diagonal (edgeVector BundleCubicWeights.X BundleCubicWeights.Y 0)*liftToFrame _ 0
    rw [BundleCubicWeights.edge_matrices.1]
    apply inFrame_edge _ _ clock (fun k=>χ k.1)
    · rw [neg_mul,mul_neg];exact congrArg Neg.neg (coeff_clock (Function.update p 0 0) j)
    · exact joint_eigenbasis.1
  · change liftToFrame _ 0*diagonal (edgeVector BundleCubicWeights.X BundleCubicWeights.Y 1)=diagonal (edgeVector BundleCubicWeights.X BundleCubicWeights.Y 1)*liftToFrame _ 0
    rw [BundleCubicWeights.edge_matrices.2.1]
    apply inFrame_edge _ _ cycle (fun k=>χ (-k.2))
    · rw [neg_mul,mul_neg];apply congrArg Neg.neg
      exact coeff_cycle (Function.update p 1 0) j (by rw [Function.update_self];norm_num) (by rw [Function.update_self];norm_num)
    · have eq : conjugate cycle=cycle := by ext a b;fin_cases a <;> fin_cases b <;> simp [conjugate,cycle]
      rw [eq];exact joint_eigenbasis.2
  · change liftToFrame _ 0*diagonal (edgeVector BundleCubicWeights.X BundleCubicWeights.Y 2)=diagonal (edgeVector BundleCubicWeights.X BundleCubicWeights.Y 2)*liftToFrame _ 0
    rw [BundleCubicWeights.edge_matrices.2.2,mul_one,one_mul]
    exact congrArg (fun A=>liftToFrame (-A) 0) (coeff_sigma (Function.update p 2 0) j)

def periodicFrame := diagonalFrame BundleCubicWeights.X BundleCubicWeights.Y fullTransport full_faces

theorem periodic27 (i j : Fin 3) (p : Cube) :
    productR (torusPath BundleCubicWeights.X BundleCubicWeights.Y) fullTransport j (Function.update p i 1)=
      productR (torusPath BundleCubicWeights.X BundleCubicWeights.Y) fullTransport j (Function.update p i 0) :=
  periodic_connection periodicFrame i j p

theorem normalized_periodic27 :
    (-(1:ℂ)/(48*(Real.pi:ℂ)^2))*integral
      (changed (torusPath BundleCubicWeights.X BundleCubicWeights.Y) fullTransport)= -1/3 := by
  rw [periodic_integral periodicFrame]
  have e : integral (cubic fullTransport)=2*integral (cubic Weyl.transport) := by
    unfold integral
    simp_rw [full_cubic]
    simp only [intervalIntegral.integral_const_mul]
  have old:=Weyl.normalized_periodic
  rw [Weyl.same_block_integral] at old
  rw [e,←old]
  ring

end OM5.BundleFrame.Exceptional
