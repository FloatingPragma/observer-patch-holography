import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! First influence brackets in calibrated optical coordinates. -/
set_option autoImplicit false

namespace ReciprocalSeamV5.Transfer

/-- Changing the origins of the three local counters cannot change this circuit sum. -/
theorem loop (l c r : ℤ)
    (lc : 2 + c - l = 2) (cr : 1 + r - c = 2) (rl : 5 + l - r = 3) : False := by
  omega

/-- The relay's optical readings b and e, the radial separation d and
the common time zero all disappear from the comparison. -/
theorem brackets (a b c d e f g : ℝ)
    (m₁ : b - a < d) (m₂ : c - b < d)
    (h₁ : e - f ≥ d) (h₂ : g - e ≥ d) : c - a < g - f := by
  linarith

/-- The four inequalities are sufficient if the later launch is later
than the early end and the two relay dates are otherwise free. -/
theorem fit (a c f g : ℝ) (start : a < c) (next : c < f)
    (gap : c - a < g - f) :
    ∃ b d e : ℝ, a < b ∧ b < c ∧ b < e ∧ f < e ∧ e < g ∧ 0 < d ∧
      b - a < d ∧ c - b < d ∧ e - f ≥ d ∧ g - e ≥ d := by
  refine ⟨(a+c)/2, (g-f)/2, (f+g)/2, ?_⟩
  repeat' first | constructor | linarith

/-- Here u,v bound the inverse scale at the end of the old
and start of the new intervals. -/
theorem growth (a b c d e f g u v : ℝ)
    (m₁ : b - a < d) (m₂ : c - b < d)
    (h₁ : e - f ≥ d) (h₂ : g - e ≥ d)
    (early : 5 * u ≤ c - a) (late : g - f ≤ 7 * v) :
    5 * u < 7 * v := by
  linarith [brackets a b c d e f g m₁ m₂ h₁ h₂]

/-- Here q is the exponential attenuation per calibrated L period.
Normalize optical time to 1-q^j relative to the earlier launch. -/
theorem exponential (b d e q : ℝ) (m₁ : b < d) (m₂ : 1 - q^5 - b < d)
    (h₁ : e - (1-q^512) ≥ d) (h₂ : (1-q^519) - e ≥ d) :
    1 - q^5 < q^512 - q^519 := by linarith

/-- A later interval cannot have the greater optical duration if it
starts later and has no greater proper duration. Assumed here via dec. -/
theorem periods (dx dy a b c d k : ℝ)
    (miss : c - a < k) (hit : d - b ≥ k)
    (dec : 513 * dy ≤ 512 * dx → d - c ≤ b - a) :
    512 * dx < 513 * dy := by
  by_contra! h
  linarith [dec h]

assert_no_sorry loop
assert_no_sorry brackets
assert_no_sorry fit
assert_no_sorry growth
assert_no_sorry exponential
assert_no_sorry periods

end ReciprocalSeamV5.Transfer
