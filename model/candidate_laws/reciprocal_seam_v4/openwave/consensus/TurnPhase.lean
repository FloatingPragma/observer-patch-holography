import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Four equal-charge slots with a binary mark. On the two-mark incidence
kernel the basis is w,w₂, neither rescaled nor orthogonalized. All phases
are relative to the unmarked word. This checks finite turn arithmetic,
assuming the stated pair appointments and their coherent use. -/

namespace ReciprocalSeam.TurnPhase
open Complex
noncomputable section

abbrev V := ℂ × ℂ

/-- The two-mark order is 01,02,03,12,13,23. The four incidence sums
vanish precisely for twice the amplitudes of a w + b w₂. -/
theorem kernel (p q r s t u : ℂ) :
    (p+q+r = 0 ∧ p+s+t = 0 ∧ q+s+u = 0 ∧ r+t+u = 0) ↔
      (u = p ∧ t = q ∧ r = -q-p ∧ s = -q-p) := by
  constructor
  · rintro ⟨a,b,c,d⟩
    refine ⟨?_, ?_, ?_, ?_⟩
    · linear_combination (-a-b+c+d)/2
    · linear_combination (-a+b-c+d)/2
    · linear_combination a
    · linear_combination (a+b+c-d)/2
  · rintro ⟨rfl,rfl,rfl,rfl⟩
    exact ⟨by ring, by ring, by ring, by ring⟩

/-- T = (1-i)/2 + (1+i)S/2 on a slot receiving amplitudes x,y. -/
def t (x y : ℂ) : ℂ := ((1-I)*x+(1+I)*y)/2

theorem vacuum (x : ℂ) : t x x = x := by unfold t; ring

theorem twice (x y : ℂ) : t (t x y) (t y x) = y := by
  unfold t
  ring_nf
  simp only [I_sq]
  ring

/-- For one mark, x is the amplitude at any vertex, y along its A edge,
z along its B edge, u across both. The two layers commute entrywise. -/
theorem one_mark (x y z u : ℂ) :
    t (t x z) (t y u) = t (t x y) (t z u) := by
  unfold t
  ring

/-- Coordinates (a,b). Swaps 01 and 23 exchange a with -a-b.
12 exchanges a with b. Swaps 02 and 13 exchange b with -a-b. -/
def T0 (x : V) : V := (t x.1 (-x.1-x.2), x.2)
def T1 (x : V) : V := (t x.1 x.2, t x.2 x.1)
def T2 (x : V) : V := (x.1, t x.2 (-x.1-x.2))

theorem invariant (a b : ℂ) :
    t (-a-b) a = -t a (-a-b) - b ∧
    -a-b = -t a b - t b a ∧
    t (-a-b) b = -a - t b (-a-b) := by
  unfold t
  exact ⟨by ring, by ring, by ring⟩

def A (x : V) := T0 (T0 x)
def B (x : V) := T2 (T2 x)

theorem layers (x : V) :
    A x = (-x.1-x.2,x.2) ∧ B x = (x.1,-x.1-x.2) := by
  constructor
  · exact Prod.ext (by
      change t (t x.1 (-x.1-x.2)) (-t x.1 (-x.1-x.2)-x.2) = _
      rw [← (invariant x.1 x.2).1, twice]) rfl
  · exact Prod.ext rfl (by
      change t (t x.2 (-x.1-x.2)) (-x.1-t x.2 (-x.1-x.2)) = _
      rw [← (invariant x.1 x.2).2.2, twice])

theorem involutions (x : V) : A (A x) = x ∧ B (B x) = x := by
  rw [(layers (A x)).1, (layers (B x)).2, (layers x).1, (layers x).2]
  exact ⟨Prod.ext (by dsimp; ring) rfl, Prod.ext rfl (by dsimp; ring)⟩

/-- AB A⁻¹ B⁻¹, restricted to the kernel. -/
def C (x : V) := A (B (A (B x)))

theorem rotation (x : V) : C x = (-x.1-x.2,x.1) := by
  unfold C
  rw [(layers _).1, (layers _).2, (layers _).1, (layers _).2]
  apply Prod.ext <;> dsimp <;> ring

def X (x : V) := T2 (T1 (T0 x))
def Y (x : V) := T0 (T2 (T1 x))

/-- Chronological 012 012 120 120 2. -/
def K (x : V) := T2 (Y (Y (X (X x))))

private theorem x_step (x : V) : X x =
    (((-4-4*I)*x.1+4*I*x.2)/8,(-4*x.1+(-6-6*I)*x.2)/8) := by
  apply Prod.ext <;> dsimp [X, T0, T1, T2, t] <;> ring_nf <;>
    simp only [I_sq, I_pow_three] <;> ring

private theorem y_step (x : V) : Y x =
    (((-6-2*I)*x.1+(2+2*I)*x.2)/8,(-4*I*x.1+(-4-8*I)*x.2)/8) := by
  apply Prod.ext <;> dsimp [Y, T0, T1, T2, t] <;> ring_nf <;>
    simp only [I_sq, I_pow_three] <;> ring

private theorem xx_step (x : V) : X (X x) =
    ((2*I*x.1+(5-5*I)*x.2)/8,((5+5*I)*x.1+7*I*x.2)/8) := by
  rw [x_step, x_step]
  apply Prod.ext <;> dsimp <;> ring_nf <;> simp only [I_sq] <;> ring

private theorem yy_step (x : V) : Y (Y x) =
    (((5+2*I)*x.1-5*I*x.2)/8,((-5+5*I)*x.1+(-5+7*I)*x.2)/8) := by
  rw [y_step, y_step]
  apply Prod.ext <;> dsimp <;> ring_nf <;> simp only [I_sq] <;> ring

theorem word (x : V) : K x =
    (((42-30*I)*x.1+(140-30*I)*x.2)/128,
      ((-36+134*I)*x.1+(-55+43*I)*x.2)/128) := by
  unfold K
  rw [yy_step, xx_step]
  apply Prod.ext <;> dsimp [T2, t] <;> ring_nf <;>
    simp only [I_sq, I_pow_three] <;> ring

def Ki (x : V) : V :=
    (((-43-55*I)*x.1+(-30-140*I)*x.2)/128,
      ((134+36*I)*x.1+(30+42*I)*x.2)/128)

theorem inverse (x : V) : Ki (K x) = x ∧ K (Ki x) = x := by
  rw [word, word]
  constructor <;> apply Prod.ext <;> dsimp [Ki] <;> ring_nf <;>
    simp only [I_sq] <;> ring

def M (x : V) := C (K (C (Ki x)))

theorem action (x : V) : M x =
    (((2731+7292*I)*x.1+(5461+5851*I)*x.2)/8192,
      ((-5461-1441*I)*x.1+(-2730-7292*I)*x.2)/8192) := by
  unfold M
  rw [rotation, word, rotation]
  apply Prod.ext <;> dsimp [Ki] <;> ring_nf <;> simp only [I_sq] <;> ring
def tr (f : V → V) := (f (1,0)).1 + (f (0,1)).2
def det (f : V → V) := (f (1,0)).1 * (f (0,1)).2 - (f (1,0)).2 * (f (0,1)).1

theorem traces : tr C = -1 ∧ det C = 1 ∧ tr M = 1/8192 ∧ det M = 1 := by
  simp only [tr, det, rotation, action]
  refine ⟨by ring, by ring, by ring, ?_⟩
  ring_nf
  simp only [I_sq]
  ring

/-- Cayley–Hamilton on the kernel gives the exact error vector. -/
theorem residual (x : V) :
    M (M x) + x = ((M x).1 / 8192, (M x).2 / 8192) := by
  rw [action, action]
  apply Prod.ext <;> dsimp <;> ring_nf <;> simp only [I_sq] <;> ring

/-- Squared norm of the six original amplitudes, including the overlap
of w and w₂. -/
def power (x : V) := (normSq x.1 + normSq x.2 + normSq (x.1+x.2))/2

theorem unitary (x : V) : power (M x) = power x := by
  rw [action]
  simp [power, normSq_apply, div_ofNat_re, div_ofNat_im]
  ring

/-- Every nonzero input on this plane attains the same relative norm
error 1/8192 for M² against -I. -/
theorem defect (x : V) : power (M (M x) + x) = power x / 8192^2 := by
  rw [residual]
  conv => rhs; rw [← unitary x]
  simp [power, normSq_apply, div_ofNat_re, div_ofNat_im]
  ring

assert_no_sorry kernel
assert_no_sorry vacuum
assert_no_sorry twice
assert_no_sorry one_mark
assert_no_sorry invariant
assert_no_sorry layers
assert_no_sorry involutions
assert_no_sorry rotation
assert_no_sorry word
assert_no_sorry inverse
assert_no_sorry action
assert_no_sorry traces
assert_no_sorry residual
assert_no_sorry unitary
assert_no_sorry defect

end
end ReciprocalSeam.TurnPhase
