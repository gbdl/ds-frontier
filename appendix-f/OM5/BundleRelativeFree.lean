module
public import OM5.BundleRelativeQuotient

/-! Affine normal form for every physical gluing word. The nil shear
is determined by the x translation. A fixed point off the quarter z
planes forces the affine transformation to be the identity. -/
@[expose] public noncomputable section
namespace OM5.BundleRelative
open ModeInventory BundleFlux

structure Frame where
  a : Bool
  b : Bool
  z : Bool
  offset : Fin 7→ℤ

def sgn (a : Bool) : ℤ := if a then -1 else 1
def sg (f : Frame) : Fin 7→ℤ := ![sgn f.a,sgn f.b,sgn f.a,sgn f.b,
  sgn f.a*sgn f.b,sgn f.a*sgn f.b,sgn f.z]
def applyFrame (f : Frame) (r : Seven) : Seven := fun i=>
  (sg f i:ℝ)*r i+(f.offset i:ℝ)/2-if i=4 then 2*(f.offset 0:ℝ)*(sg f 1:ℝ)*r 1 else 0

def joinFrame (f g : Frame) : Frame :=
  ⟨xor f.a g.a,xor f.b g.b,xor f.z g.z,fun i=>sg g i*f.offset i+g.offset i-
    if i=4 then 2*g.offset 0*sg g 1*f.offset 1 else 0⟩
def invFrame (f : Frame) : Frame := ⟨f.a,f.b,f.z,fun i=> -(sg f i)*f.offset i-
  if i=4 then 2*sg f 4*f.offset 0*f.offset 1 else 0⟩

theorem sgn_xor (a b : Bool) : sgn (xor a b)=sgn b*sgn a := by cases a <;> cases b <;> rfl
theorem sg_join (f g : Frame) (i : Fin 7) : sg (joinFrame f g) i=sg g i*sg f i := by
  fin_cases i <;> simp [sg,joinFrame,sgn_xor] <;> ring
theorem sg_sq (f : Frame) (i : Fin 7) : sg f i*sg f i=1 := by
  rcases f with ⟨a,b,z,k⟩; cases a <;> cases b <;> cases z <;> fin_cases i <;> norm_num [sg,sgn]
theorem sg_inv (f : Frame) (i : Fin 7) : sg (invFrame f) i=sg f i := by rfl

theorem join_apply (f g : Frame) (p : Seven) : applyFrame (joinFrame f g) p=applyFrame g (applyFrame f p) := by
  funext i
  simp only [applyFrame]
  simp only [sg_join]
  simp only [joinFrame,Int.cast_mul,Int.cast_add,Int.cast_sub,
    Int.cast_ite,Int.cast_zero,Int.cast_ofNat]
  by_cases h : i=4
  · subst i
    norm_num
    have tt : (sg g 4:ℝ)=sg g 0 * (sg g 1:ℝ) := by change ((sgn g.a*sgn g.b:ℤ):ℝ)=_;push_cast;rfl
    rw [tt];ring
  · simp [h];ring

theorem inv_apply (f : Frame) (p : Seven) : applyFrame (invFrame f) (applyFrame f p)=p := by
  funext i
  simp only [applyFrame]
  simp only [sg_inv]
  simp only [invFrame,Int.cast_mul,Int.cast_neg,Int.cast_sub,Int.cast_ofNat,
    Int.cast_ite,Int.cast_zero]
  have sq (j : Fin 7) : (sg f j:ℝ)*(sg f j:ℝ)=1 := by exact_mod_cast sg_sq f j
  by_cases h : i=4
  · subst i
    norm_num
    have tt : (sg f 4:ℝ)=sg f 0*(sg f 1:ℝ) := by change ((sgn f.a*sgn f.b:ℤ):ℝ)=_;push_cast;rfl
    rw [tt]
    linear_combination (p 4*(sg f 1:ℝ)^2)*(sq 0) +
      p 4 * (sq 1)
  · simp [h];linear_combination p i*sq i

def zeroFrame : Frame := ⟨false,false,false,fun _=>0⟩
def latticeFrame (j : Fin 7→ℤ) : Frame := ⟨false,false,false,fun i=>2*j i⟩
def glideFrame : Generator→Frame
  | .a=>⟨true,false,false,![0,1,0,0,2,1,0]⟩
  | .b=>⟨false,true,false,![1,0,0,0,0,0,0]⟩
  | .p=>⟨false,false,true,0⟩
  | .omega=>⟨false,false,true,![0,0,1,1,1,1,1]⟩

def wordFrame : Word→Frame
  | .one=>zeroFrame
  | .glide g=>glideFrame g
  | .nil j=>latticeFrame j
  | .inv w=>invFrame (wordFrame w)
  | .thenDo w v=>joinFrame (wordFrame w) (wordFrame v)

theorem frame_formula (w : Word) (p : Seven) : wordMap w p=applyFrame (wordFrame w) p := by
  induction w generalizing p with
  | one => funext i;fin_cases i <;> simp [wordMap,wordFrame,zeroFrame,applyFrame,sg,sgn]
  | nil j => funext i;fin_cases i <;> simp [wordMap,wordFrame,affineDeck,latticeFrame,applyFrame,sg,sgn,deck] <;> ring_nf <;> simp
  | glide g => funext i;cases g <;> fin_cases i <;> norm_num [wordMap,wordFrame,affineGlide,glideFrame,applyFrame,sg,sgn,coverMap] <;> ring
  | thenDo w v ih ig => change wordMap v (wordMap w p)=_;rw [ih,ig,wordFrame,join_apply]
  | inv w ih =>
    let q:=(wordMap w).symm p
    have e : applyFrame (wordFrame w) q=p := by rw [←ih];exact (wordMap w).apply_symm_apply p
    change q=applyFrame (invFrame (wordFrame w)) p
    rw [←e,inv_apply]

def bit (b : Bool) : ℤ := if b then 1 else 0
def compatible (f : Frame) := f.offset 0 % 2=bit f.b ∧ f.offset 1 % 2=bit f.a ∧
  (f.offset 5-f.offset 6)%2=bit f.a

theorem sg_mod (f : Frame) (i : Fin 7) : sg f i%2=1 := by
  rcases f with ⟨a,b,z,k⟩;cases a <;> cases b <;> cases z <;> fin_cases i <;> norm_num [sg,sgn]
theorem mod_mul (f : Frame) (i : Fin 7) (t : ℤ) : (sg f i*t)%2=t%2 := by
  rw [Int.mul_emod,sg_mod,one_mul,Int.emod_emod]

theorem join_compatible {f g : Frame} (hf : compatible f) (hg : compatible g) : compatible (joinFrame f g) := by
  obtain ⟨a,b,c⟩:=hf;obtain ⟨d,e,h⟩:=hg
  have m (i : Fin 7) := mod_mul g i (f.offset i)
  unfold compatible joinFrame
  norm_num
  have m0:=m 0; have m1:=m 1;have m5:=m 5;have m6:=m 6
  cases fa:f.a <;> cases fb:f.b <;> cases ga:g.a <;> cases gb:g.b <;>
    simp [fa,fb,ga,gb,bit] at * <;> omega 

theorem inv_compatible {f : Frame} (hf : compatible f) : compatible (invFrame f) := by
  obtain ⟨a,b,c⟩:=hf
  have h (i : Fin 7) := mod_mul f i (f.offset i)
  have h0:=h 0;have h1:=h 1;have h5:=h 5;have h6:=h 6
  unfold compatible invFrame
  norm_num
  cases fa:f.a <;> cases fb:f.b <;> simp [fa,fb,bit] at * <;> omega

theorem word_compatible (w : Word) : compatible (wordFrame w) := by
  induction w with
  | one => simp [compatible,wordFrame,zeroFrame,bit]
  | glide g => cases g <;> norm_num [compatible,wordFrame,glideFrame,bit]
  | nil j => simp [wordFrame,latticeFrame,compatible,bit]
  | inv w h => exact inv_compatible h
  | thenDo w v ih ig => exact join_compatible ih ig

/-- A word fixing a point outside the quarter-z planes is the identity
map of the whole cover. This includes the additional small-fibre glide. -/
theorem free_off_planes (p : Seven) (off : ∀k : ℤ,p 6≠(k:ℝ)/4) (w : Word) (hw : wordMap w p=p) :
    wordMap w=Homeomorph.refl Seven := by
  let f:=wordFrame w
  have fixed : applyFrame f p=p := by rw [←frame_formula,hw]
  obtain ⟨b,a,s⟩:=word_compatible w
  change f.offset 0%2=bit f.b at b
  change f.offset 1%2=bit f.a at a
  change (f.offset 5-f.offset 6)%2=bit f.a at s
  have z:=congrFun fixed 6
  have freeZ : f.z=false := by
    cases hz:f.z
    · rfl
    · exfalso
      apply off (f.offset 6)
      simp [applyFrame,sg,sgn,hz] at z
      linarith
  have nz : f.offset 6=0 := by
    simp [applyFrame,sg,sgn,freeZ] at z
    exact z
  have ab : f.a=false ∧ f.b=false := by
    cases fa:f.a <;> cases fb:f.b
    · exact ⟨rfl,rfl⟩
    · have x:=congrFun fixed 0
      simp [applyFrame,sg,sgn,fa] at x
      simp [fb,bit,x] at b
    · have y:=congrFun fixed 1
      simp [applyFrame,sg,sgn,fb] at y
      simp [fa,bit,y] at a
    · have d:=congrFun fixed 5
      simp [applyFrame,sg,sgn,fa,fb] at d
      simp [fa,bit,d,nz] at s
  have allSigns (i : Fin 7) : sg f i=1 := by fin_cases i <;> simp [sg,sgn,ab.1,ab.2,freeZ]
  have ox:=congrFun fixed 0
  simp [applyFrame,allSigns] at ox
  have offsets (i : Fin 7) : f.offset i=0 := by
    have h:=congrFun fixed i
    simpa [applyFrame,allSigns,ox] using h
  apply Homeomorph.ext;intro q
  rw [frame_formula]
  change applyFrame f q=q
  funext i;simp [applyFrame,allSigns,offsets]

end OM5.BundleRelative
