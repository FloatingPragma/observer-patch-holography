import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.RegionalBoundary

/-- Each argument is the conditional mean of any one-run measurement in one
of the four writer preparations. The physical product is their midpoint. -/
theorem measured_midpoint (a b c d : ℝ) :
    (7*a+b+c+7*d)/16 + (a+7*b+7*c+d)/16 = 2*((a+b+c+d)/4) := by ring

/-- Mix both preparations towards the independently observed product by the
same amount. Whatever the common area coefficient, one of the two residuals
is at least the common entropy gain. This includes a random area detector
whose conditional response is the same in all three preparations. -/
theorem shared_residual_bound (direct crossed prod s η ε : ℝ)
    (midpoint : direct+crossed = 2*prod) :
    s ≤ max |s + η*ε*(prod-direct)| |s + η*ε*(prod-crossed)| := by
  have cancel : (prod-direct) + (prod-crossed) = 0 := by linarith
  have sum : (s+η*ε*(prod-direct)) + (s+η*ε*(prod-crossed)) = 2*s := by
    linear_combination η*ε*cancel
  have left := le_trans (le_abs_self (s+η*ε*(prod-direct)))
    (le_max_left |s+η*ε*(prod-direct)| |s+η*ε*(prod-crossed)|)
  have right := le_trans (le_abs_self (s+η*ε*(prod-crossed)))
    (le_max_right |s+η*ε*(prod-direct)| |s+η*ε*(prod-crossed)|)
  linarith

/-- The measured wait during one out-and-back includes one of Z's ticks
inside one neighbour tick, and a later out-and-back includes four neighbour
ticks inside four Z ticks. Any strictly positive total travel excludes an
exact constant-duration calibration of these integer receipt intervals. -/
theorem nested_trips (z neighbour : ℝ)
    (first : 0 < neighbour-z) (fourth : 0 < 4*z-4*neighbour) : False := by
  linarith

/-- Retain arbitrary send phases in one whole period, any relative clock
rate, and an arbitrary offset. Even one outward directed door then requires
a nonzero spread of travel times on three named passive payments. -/
theorem directed_transit_span (q offset u₁ u₄ u₆ t₁ t₄ t₆ R : ℝ)
    (h₁ : t₁ = q + offset - (3+u₁))
    (h₄ : t₄ = 7*q + offset - (12+u₄))
    (h₆ : t₆ = 12*q + offset - (17+u₆))
    (p₁ : u₁ ≤ 1) (p₄ : 0 ≤ u₄) (p₆ : u₆ ≤ 1)
    (low : t₁-t₄ ≤ R) (high : t₆-t₄ ≤ R) : (4:ℝ)/11 ≤ R := by
  linarith

assert_no_sorry directed_transit_span
assert_no_sorry measured_midpoint
assert_no_sorry shared_residual_bound
assert_no_sorry nested_trips

end OPH.RegionalBoundary
