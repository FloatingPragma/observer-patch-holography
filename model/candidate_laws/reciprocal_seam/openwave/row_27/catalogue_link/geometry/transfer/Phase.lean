import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-! Algebra of sign-reversed phase detection and reciprocal transfer.
Identification as a proper interval or spatial angle is separate. -/
namespace ReciprocalSeam.TransferPhase
set_option autoImplicit false

/-- The pilot is isolated on either arm even if its local marker differs. -/
theorem reversal {R : Type*} [CommRing R] (a b p q : R) :
    (a*p)*(b*q) = (a*q)*(b*p) := by ring

theorem phase (offset signal : ℝ) :
    -27*((offset - signal/54)-(offset + signal/54)) = signal ∧
    ((offset - signal/54)+(offset + signal/54))/2 = offset := by
  constructor <;> ring

/-- Sum and difference transfer after clearing both oscillator denominators. -/
theorem modes (k l z : ℝ) :
    let x := (1-z)^2+k*z/9
    let y := (1-z)^2+l*z/9
    (y-x)/3 = (l-k)*z/27 ∧
    (y+2*x)/3 = 1-(2-(l+2*k)/27)*z+z^2 := by
  dsimp
  constructor <;> ring

/-- Multiplication here includes convolution of formal power series. -/
theorem cancel {R : Type*} [CommRing R] (s t a b d e u v : R)
    (law : u*e=v*d) :
    u*(s*b*e)*(t*a*e) = v*(s*a*e)*(t*b*d) := by
  calc
    _ = (u*e)*(s*b*t*a*e) := by ring
    _ = _ := by rw [law]; ring

theorem held {R : Type*} [CommRing R] (s t a b d e u v : R)
    (law : u*e=v*d) :
    u*(t*b*e)*(s*a*e) = v*(s*b*d)*(t*a*e) := by
  calc
    _ = (u*e)*(s*b*t*a*e) := by ring
    _ = _ := by rw [law]; ring

/-- Ratio g z/(1-r z+z²) after leading taps have been isolated. -/
theorem taps (a b c d e f h k g r : ℝ)
    (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0) (hd : d ≠ 0)
    (first : a*b = g*c*d)
    (next : e*b+a*f-r*a*b = g*(h*d+c*k)) :
    a*b/(c*d) = g ∧ e/a+f/b-h/c-k/d = r := by
  constructor
  · rw [first, mul_assoc, mul_div_cancel_right₀ _ (mul_ne_zero hc hd)]
  · field_simp
    linear_combination c*d * next - (h*d+c*k) * first

theorem decode (k l : ℝ) :
    let g := (l-k)/27
    let r := 2-(l+2*k)/27
    9*(2-r-g)=k ∧ 9*(2-r+2*g)=l := by
  dsimp
  constructor <;> ring

theorem tolerance (k l g r : ℝ) (hg : |g-(l-k)/27| ≤ 4*(1/10^8))
    (hr : |r-(2-(l+2*k)/27)| ≤ 77*(1/10^8)) :
    |9*(2-r-g)-k| ≤ 765/10^8 ∧ |9*(2-r+2*g)-l| ≤ 765/10^8 := by
  obtain ⟨h₁,h₂⟩ := abs_le.mp hg
  obtain ⟨h₃,h₄⟩ := abs_le.mp hr
  constructor <;> apply abs_le.mpr <;> constructor <;> linarith

assert_no_sorry reversal
assert_no_sorry phase
assert_no_sorry modes
assert_no_sorry cancel
assert_no_sorry held
assert_no_sorry taps
assert_no_sorry decode
assert_no_sorry tolerance
end ReciprocalSeam.TransferPhase
