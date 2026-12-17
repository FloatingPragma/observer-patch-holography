import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Gain invariants for the G return experiment. The finite candidate
separations at both electric receivers are checked by rail_elapsed.py. -/
namespace ReciprocalSeamV4.RailElapsed

/-- A held tap interpolated or extrapolated from two training taps
commutes with any affine receiver response. -/
theorem held (a b x y t : ℝ) :
    a + b * ((1-t)*x + t*y) = (1-t)*(a+b*x) + t*(a+b*y) := by
  ring

/-- Error of range normalization. Here x is the measured tap, l and
h the measured extremes and t the true fraction between the extremes. -/
theorem normalized (x l h x₀ l₀ h₀ t e : ℝ) (t0 : 0 ≤ t) (t1 : t ≤ 1)
    (interp : x₀ = (1-t)*l₀ + t*h₀)
    (hx : |x-x₀| ≤ e) (hl : |l-l₀| ≤ e) (hh : |h-h₀| ≤ e) :
    |(x-l) - t*(h-l)| ≤ 2*e := by
  rw [abs_le] at hx hl hh ⊢
  constructor
  · linarith [mul_le_mul_of_nonneg_left hl.2 (sub_nonneg.mpr t1),
      mul_le_mul_of_nonneg_left hh.2 t0]
  · linarith [mul_le_mul_of_nonneg_left hl.1 (sub_nonneg.mpr t1),
      mul_le_mul_of_nonneg_left hh.1 t0]

/-- Cross multiplication cancels different source and detector gains. -/
theorem rectangle (a b c d x y z w : ℝ) :
    (a*c*x)*(b*d*y)*(z*w) = (a*d*z)*(b*c*w)*(x*y) := by
  ring

/-- Four ordered marks cannot resolve the two outer gaps under unknown
endpoint gains. Reversal adds these four log gains to the six log rates.
Here u,v are the log ratios of the reversed 01 and 02 rates. -/
theorem reverse (u v : ℝ) :
    let a := (u+v)/2
    let b := (u-v)/2
    a+b=u ∧ a+(-b)=v ∧ a+(-a)=0 ∧ b+(-b)=0 ∧ b+(-a)=-v ∧ -b+(-a)=-u := by
  dsimp
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> ring

assert_no_sorry held
assert_no_sorry normalized
assert_no_sorry rectangle
assert_no_sorry reverse

end ReciprocalSeamV4.RailElapsed
