module
public import OM5.BundleFramePhysical
public import OM5.BundleExceptionalTransport

/-! Both matrices in the periodicizing product are actual elements of
the same compact cubic group. -/
@[expose] public noncomputable section
namespace OM5.BundleFrame.Exceptional
open Matrix BundleProjector Cubic Weyl BundleHolonomy
open scoped Matrix Kronecker
set_option backward.isDefEq.respectTransparency false

theorem adapt_star (A : Mat Index) : (adapt A)ᴴ=adapt Aᴴ := by
  have h : (9:ℂ) • Fiᴴ=F := by
    have z := congrArg Matrix.conjTranspose scaled_adjoint
    simpa only [conjTranspose_conjTranspose,conjTranspose_smul,star_ofNat] using z.symm
  calc _=Fᴴ*Aᴴ*Fiᴴ := by simp [adapt,mul_assoc]
       _=Fi*Aᴴ*((9:ℂ) • Fiᴴ) := by rw [scaled_adjoint,Matrix.smul_mul,Matrix.smul_mul,Matrix.mul_smul]
       _=_ := by rw [h];rfl

def Hmatrix (g : H) := adapt (blockDiagonal (representation g))

theorem Hmatrix_unitary (g : H) : Hmatrix g∈Matrix.unitaryGroup Index ℂ := by
  rw [Matrix.mem_unitaryGroup_iff',Matrix.star_eq_conjTranspose,Hmatrix,adapt_star,adapt_mul,
    blockDiagonal_conjTranspose,←blockDiagonal_mul]
  have un : (fun i=>(representation g i)ᴴ * representation g i)=(1 : I₃→Mat I₉) :=
    funext fun i=>Matrix.mem_unitaryGroup_iff'.mp (unitary_blocks g i)
  rw [un,blockDiagonal_one,adapt_one]

theorem Hmatrix_synthesis (g : H) (v : Index→ℂ) : synth ((Hmatrix g) *ᵥ v)=action g (synth v) := by
  have d (A : I₃→Mat I₉) (w : Index→ℂ) (k : Index) :
      (blockDiagonal A *ᵥ w) k=(A k.2 *ᵥ fun j=>w (j,k.2)) k.1 := by
    simp [Matrix.mulVec,dotProduct,blockDiagonal_apply,Fintype.sum_prod_type,ite_mul,Finset.sum_ite_eq,Finset.sum_ite_eq']
  funext slot a b
  rw [←synthesis _ ((a,b),slot),Matrix.mulVec_mulVec,Hmatrix,adapt,←mul_assoc,←mul_assoc,inverse.2,one_mul,
    ←Matrix.mulVec_mulVec,d,action]
  change _=(representation g slot *ᵥ (fun j : I₉=>synth v slot j.1 j.2)) (a,b)
  simp only [synthesis]

theorem Hmatrix_cubic (g : H) (v : Index→ℂ) : invariant (synth (Hmatrix g *ᵥ v))=invariant (synth v) := by
  rw [Hmatrix_synthesis,action_preserves]

def embed : H →* stabilizer where
  toFun g := ⟨⟨Hmatrix g,Hmatrix_unitary g⟩,Hmatrix_cubic g⟩
  map_one' := by apply Subtype.ext;apply Subtype.ext;change Hmatrix 1=1;simp [Hmatrix,adapt_one]
  map_mul' g k := by
    apply Subtype.ext;apply Subtype.ext;change Hmatrix (g*k)=Hmatrix g*Hmatrix k
    simp only [Hmatrix,map_mul,adapt_mul,←blockDiagonal_mul];rfl

theorem embed_injective : Function.Injective embed := by
  intro g k h
  apply faithful
  have e : Hmatrix g=Hmatrix k := congrArg (fun t : stabilizer=>t.val.val) h
  apply Matrix.blockDiagonal_injective
  have cancel (A : Mat Index) : F*(adapt A)*Fi=A := by
    unfold adapt;rw [←mul_assoc,←mul_assoc,inverse.2,one_mul,mul_assoc,inverse.2,mul_one]
  exact (cancel _).symm.trans ((congrArg (fun x : Mat Index=>F*x*Fi) e).trans (cancel _))

theorem physical_group_matrix (p : Cube) : (embed (physicalH p)).val.val=fullTransport.val p := by
  change adapt (blockDiagonal (representation (mapH (physicalTriple p))))=adapt (blockDiagonal (slots (q p) 1))
  apply congrArg adapt;apply congrArg blockDiagonal;funext i
  change (physicalTriple p i).val ⊗ₖ (physicalTriple p (i+1)).val.map (starRingEnd ℂ)=_
  fin_cases i <;> simp [physicalTriple,slots,lifted,conjugate,Matrix.map_one]

def changedGroup (p : Cube) : stabilizer := compensator p*embed (physicalH p)

theorem changed_group_matrix (p : Cube) : (changedGroup p).val.val=
    (torusPath genX genY).val p*fullTransport.val p := by
  change (compensator p).val.val*(embed (physicalH p)).val.val=_
  rw [physical_group_matrix];rfl

end OM5.BundleFrame.Exceptional
