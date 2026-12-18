module
public import OM5.BundleFluxCollapseEquivariant
public import Mathlib.Analysis.Calculus.Deriv.Slope

/-! The pole is attained transversely once per sheet. In normal coordinates
the first four sphere coordinates have derivative 2π times the oriented
normal frame. -/
@[expose] public noncomputable section
namespace OM5.BundleFlux
open ModeInventory BundleFluxGravity Real Filter
open scoped Topology

def ray (l : Label) (v : Four) (t : ℝ) : Ntorus := fun i=>center l i+((t*v i : ℝ):UnitAddCircle)

@[fun_prop] theorem continuous_ray (l : Label) (v : Four) : Continuous (ray l v) := by
  unfold ray;fun_prop

theorem ray_zero (l : Label) (v : Four) : ray l v 0=center l := by funext i;simp [ray]

theorem ray_sines (l : Label) (v : Four) (t : ℝ) (i : Fin 4) :
    sines (ray l v t) (center l) i=phaseS (t*v i) := by
  rw [sines,ray,add_sub_cancel_left,(phase_coordinates _).2]

theorem frame_expansion (l : Label) (x : ℝ) (v : Four) (i : Fin 4) :
    tubeFrame l x v i=∑j,tubeFrame l x (basisVector j) i*v j := by
  unfold tubeFrame; split <;> fin_cases i <;> simp [nSign,nrot,basisVector,Fin.sum_univ_succ] <;> ring

theorem ray_sine_jet (l : Label) (v : Four) (i : Fin 4) :
    HasDerivAt (fun t=>sines (ray l v t) (center l) i) (2*π*v i) 0 := by
  simp_rw [ray_sines,phaseS]
  have d := (((hasDerivAt_id (0:ℝ)).mul_const (v i)).const_mul (2*π)).sin
  simpa [Function.comp_def] using d

theorem ray_frame_jet (l : Label) (x : ℝ) (v : Four) (i : Fin 4) :
    HasDerivAt (fun t=>tubeFrame l x (sines (ray l v t) (center l)) i) (2*π*tubeFrame l x v i) 0 := by
  rw [show (fun t=>tubeFrame l x (sines (ray l v t) (center l)) i)=
    (fun t=>∑j,tubeFrame l x (basisVector j) i*sines (ray l v t) (center l) j) from
    funext (fun t=>frame_expansion l x _ i),frame_expansion l x v i]
  rw [Finset.mul_sum]
  convert! HasDerivAt.fun_sum (u:=Finset.univ) (fun j _=>(ray_sine_jet l v j).const_mul
    (tubeFrame l x (basisVector j) i)) using 1
  apply Finset.sum_congr rfl;intro j _; ring

/-- Multiplying a vanishing differentiable vector coordinate by a
continuous scalar equal to one preserves its first derivative. -/
private theorem continuous_times_vanishing {a f : ℝ→ℝ} {d : ℝ}
    (ha : ContinuousAt a 0) (one : a 0=1) (zero : f 0=0) (h : HasDerivAt f d 0) :
    HasDerivAt (fun t=>a t*f t) d 0 := by
  rw [hasDerivAt_iff_tendsto_slope_zero] at h ⊢
  simp only [zero_add,zero,sub_zero,mul_zero,smul_eq_mul] at h ⊢
  have b := (ha.tendsto.mono_left (nhdsWithin_le_nhds : 𝓝[≠] (0:ℝ)≤𝓝 0)).mul h
  rw [one,one_mul] at b
  simpa only [mul_left_comm] using! b

def scaling (l : Label) (x : ℝ) (q : Ntorus) := gain q l/norm5 (raw l x q)

@[fun_prop] theorem continuous_scaling (l : Label) (x : ℝ) : Continuous (scaling l x) := by
  unfold scaling
  apply (continuous_gain l).div
  · unfold norm5;fun_prop
  · intro q;exact (norm5_pos (raw_nonzero l x q)).ne'

theorem scaling_center (l : Label) (x : ℝ) : scaling l x (center l)=1 := by
  have d : distanceDefect (center l) l=0 := (deficit_zero ..).mpr rfl
  have s : sines (center l) (center l)=0 := by funext i;simp [sines,ts,phase]
  have g:=gain_center l
  simp [scaling,norm5,raw,d,s,(frame_zero l x 0).mpr rfl,lift5,Fin.sum_univ_succ,g.le,g.ne']

theorem ray_derivative (l : Label) (x : ℝ) (v : Four) (i : Fin 4) :
    HasDerivAt (fun t=>globalMap x (ray l v t) i.castSucc) (2*π*tubeFrame l x v i) 0 := by
  have f := ray_frame_jet l x v i
  have z : tubeFrame l x (sines (ray l v 0) (center l)) i=0 := by
    rw [ray_zero];have s : sines (center l) (center l)=0 := by funext j;simp [sines,ts,phase]
    rw [s,(frame_zero l x 0).mpr rfl];rfl
  have a : ContinuousAt (fun t=>scaling l x (ray l v t)) 0 :=
    ((continuous_scaling l x).comp (continuous_ray l v)).continuousAt
  have d := continuous_times_vanishing a (by rw [ray_zero,scaling_center]) z f
  apply d.congr_of_eventuallyEq
  have gp : 0<gain (ray l v 0) l := by rw [ray_zero];exact gain_center l
  filter_upwards [continuousAt_const.eventually_lt ((continuous_gain l).comp (continuous_ray l v)).continuousAt gp] with t ht
  rw [global_active l x _ ht]
  fin_cases i <;> simp [localMap,raw,lift5,scaling] <;> ring

theorem positive_pole_jacobian (l : Label) (x : ℝ) :
    jac (fun j i=>deriv (fun t=>globalMap x (ray l (basisVector j) t) i.castSucc) 0)=(2*π)^4 ∧
      0<(2*π)^4 := by
  simp_rw [(ray_derivative ..).deriv]
  have d := Matrix.det_mul_column (fun _:Fin 4=>2*π) (Matrix.of fun i j=>tubeFrame l x (basisVector j) i)
  change jac (fun j i=> 2*π*tubeFrame l x (basisVector j) i)=(2*π)^4 ∧ _
  constructor
  · calc _=(∏_ : Fin 4,2*π)*jac (fun j=>tubeFrame l x (basisVector j)) := d
         _=_ := by simp [frame_orientation]
  · positivity

end OM5.BundleFlux
