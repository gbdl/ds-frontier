module
public import OM5.BundleGaugeCS

/-! Constant right multipliers of the full 27-dimensional transport itself
in the periodic frame. The v law holds on a collar of the seam. -/
@[expose] public noncomputable section
namespace OM5.BundleGaugeChange
open Matrix BundleFrame BundleGaugeCS BundleFrame.Exceptional BundleFrame.Cubic BundleFrame.Weyl
open BundleProjector (Cube e q phase wallU u_face sigma_face v_face_collar)
open PhysicalWall (clock cycle zeta)
open scoped Matrix Kronecker
set_option backward.isDefEq.respectTransparency false

abbrev kPath := diagPath genX genY
abbrev edge (i : Fin 3) := diagonal (edgeVector genX genY i)

private theorem lift_edge (A B K : Mat I₃) (d : I₉→ℂ) (h : A*K=K*B)
    (ev : (K ⊗ₖ conjugate K)*basis=basis*diagonal d) :
    liftToFrame A 1*diagonal (fun k : Index=>d k.1)=diagonal (fun k : Index=>d k.1)*liftToFrame B 1 := by
  have eq : diagonal (fun k : Index=>d k.1)=adapt (edge27 K) := by
    unfold adapt;rw [mul_assoc,eigen_edge K d ev,←mul_assoc,inverse.1,one_mul]
  rw [eq,liftToFrame,liftToFrame,adapt_mul,adapt_mul]
  apply congrArg adapt
  unfold physical edge27
  rw [Matrix.kronecker_one,←blockDiagonal_mul,←blockDiagonal_mul]
  congr 1;funext j
  fin_cases j <;> simp [slots,lifted,←Matrix.mul_kronecker_mul,h,conjugate,←Matrix.map_mul]

theorem path_add (p r : Cube) : kPath (p+r)=kPath p*kPath r := by
  simp only [kPath,diagPath,diagonal_mul_diagonal];congr 1;funext a
  simp only [Pi.add_apply,BundleProjector.phase_add,Pi.mul_apply];ring

private theorem undo_edge (i : Fin 3) : kPath (e i)*edge i=1 := by
  have z : Function.update (0:Cube) i 0=0 := Function.update_eq_self ..
  have o : Function.update (0:Cube) i 1=e i := by
    funext k; by_cases h:k=i
    · subst k;simp [e]
    · simp [e,Function.update_of_ne h,Pi.single_eq_of_ne h]
  simpa [z,o,diagPath,phase] using torus_undo genX genY i (0:Cube)

private theorem side (i : Fin 3) (p : Cube)
    (h : fullTransport.val (p+e i)*edge i=edge i*fullTransport.val p) :
    V.val (p+e i)=V.val p*kPath (e i) := by
  have rev : edge i*kPath (e i)=1 := mul_eq_one_comm.mp (undo_edge i)
  change kPath (p+e i)*fullTransport.val (p+e i)=kPath p*fullTransport.val p*kPath (e i)
  calc _= kPath (p+e i)*fullTransport.val (p+e i)*(edge i*kPath (e i)) := by rw [rev,mul_one]
       _= kPath p*(kPath (e i)*edge i)*fullTransport.val p*kPath (e i) := by
          rw [path_add]
          have he := congrArg (fun m : Mat Index=>m*kPath (e i)) h
          simp only [mul_assoc] at he ⊢
          rw [he]
       _=_ := by rw [undo_edge,mul_one]

theorem u_monodromy (p : Cube) : V.val (p+e 0)=V.val p*kPath (e 0) := by
  apply side
  change liftToFrame _ 1*edge 0=edge 0*liftToFrame _ 1
  unfold edge; rw [BundleCubicWeights.edge_matrices.1]
  apply lift_edge _ _ clock (fun k=>χ k.1) _ joint_eigenbasis.1
  simpa [q,e,Pi.single_apply] using u_face (p 0) (p 1) (p 2)

theorem v_monodromy (p : Cube) (l : -1/4≤p 1) (h : p 1≤1/4) :
    V.val (p+e 1)=V.val p*kPath (e 1) := by
  apply side
  change liftToFrame _ 1*edge 1=edge 1*liftToFrame _ 1
  unfold edge;rw [BundleCubicWeights.edge_matrices.2.1]
  apply lift_edge _ _ cycle (fun k=>χ (-k.2))
  · simpa [q,e,Pi.single_apply] using v_face_collar (p 0) (p 1) (p 2) l h
  · have eq : conjugate cycle=cycle := by ext a b;fin_cases a <;> fin_cases b <;> simp [conjugate,cycle]
    rw [eq];exact joint_eigenbasis.2

def sigmaMatrix : Mat Index := liftToFrame (zeta • (1:Mat I₃)) 1

theorem lift_product (A B : Mat I₃) : liftToFrame A 1*liftToFrame B 1=liftToFrame (A*B) 1 := by
  simp only [liftToFrame,adapt_mul,physical_mul,one_mul]

theorem sigma_cube : sigmaMatrix^3=1 := by
  rw [pow_succ,pow_succ,pow_one,sigmaMatrix,lift_product,lift_product]
  simp only [Matrix.smul_mul,Matrix.mul_smul,smul_smul,one_mul,mul_one]
  rw [show zeta*(zeta*zeta)=zeta^3 by ring,BundleHolonomy.zeta_root.pow_eq_one,one_smul,
    liftToFrame,physical_one,adapt_one]

theorem sigma_monodromy (p : Cube) : V.val (p+e 2)=V.val p*sigmaMatrix := by
  have z : kPath (p+e 2)=kPath p := by simp [kPath,diagPath,e,Pi.single_apply]
  change kPath (p+e 2)*liftToFrame (q (p+e 2)) 1=kPath p*liftToFrame (q p) 1*sigmaMatrix
  rw [z,mul_assoc,sigmaMatrix,lift_product]
  congr 2
  simpa [q,e,Pi.single_apply,Matrix.mul_smul] using sigma_face (p 0) (p 1) (p 2)

end OM5.BundleGaugeChange
