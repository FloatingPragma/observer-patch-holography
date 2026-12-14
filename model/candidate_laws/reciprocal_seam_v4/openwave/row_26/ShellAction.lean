import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Conditional scalar implications. Geometry, matching and conversions
are separate hypotheses. All changes are first variations. -/
namespace ReciprocalSeam.ShellAction

theorem source {a b c d e s h₂ h₃ : ℝ}
    (two : 190*h₂ = s*(9*b + 12*c + 9*d))
    (three : 190*h₃ = s*(10*a + 16*b + 18*c + 16*d + 10*e)) :
    19*(3*h₃-2*h₂) = 3*s*(a+b+c+d+e) := by
  linarith

/-- k = π η L², J is the unknown interior contribution. -/
theorem eliminate {h₂ h₃ k J μ e₂ e₃ : ℝ}
    (inner : |h₂-J/2| ≤ e₂) (outer : |h₃-(J+20*k*μ)/3| ≤ e₃) :
    |3*h₃-2*h₂-20*k*μ| ≤ 3*e₃+2*e₂ := by
  obtain ⟨a,b⟩ := abs_le.mp inner
  obtain ⟨c,d⟩ := abs_le.mp outer
  apply abs_le.mpr
  constructor <;> linarith

/-- z is L per tick duration. A full work attribution is assumed. -/
theorem end_calibration {z w s p a h q μ : ℝ} (hw : 0 < w)
    (end_gain : p*q = 8*w) (measure : 19*h = 3*s*q)
    (area : h = 20*p*a*μ) (work : 4*a*μ = w*z) :
    95*p^2*z = 24*s := by
  apply mul_right_cancel₀ hw.ne'
  linarith only [congrArg (fun t : ℝ => p*t) measure,
    congrArg (fun t : ℝ => p*t) area, congrArg (fun t : ℝ => s*t) end_gain,
    congrArg (fun t : ℝ => p^2*t) work]

theorem echo {z delay : ℝ} (short : z ≤ 142/10000)
    (arrival : 4 < 4*z + delay) : 39432/10000 < delay := by
  linarith

assert_no_sorry source
assert_no_sorry eliminate
assert_no_sorry end_calibration
assert_no_sorry echo

end ReciprocalSeam.ShellAction
