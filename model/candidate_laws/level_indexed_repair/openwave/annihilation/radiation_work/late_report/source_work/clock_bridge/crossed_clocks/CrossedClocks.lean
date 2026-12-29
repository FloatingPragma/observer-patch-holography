import Mathlib.Tactic

namespace OPH.CrossedClocks

/-- Each outer gap maximizes proper time and its two peer gaps have the
    other clock's constant positive duration. Independent units are allowed. -/
theorem incompatible_fixed_periods (a b : ℝ) (positive : 0 < a)
    (first : 2 * b ≤ a) (returning : 2 * a ≤ b) : False := by
  linarith

/-- For each observer, use a lower bound on its two inner durations and an
    upper bound on its outer duration. A competing path through the other
    observer may accumulate up to f times the outer observer's proper time. -/
theorem variation_budget (aLo bLo aHi bHi fa fb : ℝ)
    (apos : 0 ≤ aLo) (bpos : 0 ≤ bLo)
    (first : 2 * bLo ≤ fa * aHi) (returning : 2 * aLo ≤ fb * bHi) :
    4 * (aLo * bLo) ≤ (fa * fb) * (aHi * bHi) := by
  calc
    4 * (aLo * bLo) = (2 * bLo) * (2 * aLo) := by ring
    _ ≤ (fa * aHi) * (fb * bHi) :=
      mul_le_mul first returning (by positivity) (le_trans (by positivity) first)
    _ = (fa * fb) * (aHi * bHi) := by ring

/-- When both outer paths maximize, at least one observer's longest
    receipt gap is at least twice its shortest in this comparison. -/
theorem one_double_range (aLo bLo aHi bHi : ℝ)
    (first : 2 * bLo ≤ aHi) (returning : 2 * aLo ≤ bHi) :
    2 * aLo ≤ aHi ∨ 2 * bLo ≤ bHi := by
  rcases le_total aLo bLo with h | h
  · left; linarith
  · right; linarith

/-- In one stationary reconstruction the two clocks are separated by d.
    A causal path between them and back costs at least 2d/c on each release.
    The clock windows are for 26 (a) and 13 (b), dated by release number. -/
theorem two_release_budget (d c a15 a27 b15 b27 : ℝ)
    (first : 2*d + c*b15 ≤ c*a15) (second : 2*d + c*a27 ≤ c*b27) :
    4*d ≤ c * ((a15 - a27) + (b27 - b15)) := by
  nlinarith

/-- A clock rule depending only on the observer and the two incoming doors
    gives the same a on both releases and the same b on both releases. -/
theorem same_donor_windows (d c a b : ℝ) (nonneg : 0 ≤ d)
    (first : 2*d + c*b ≤ c*a) (second : 2*d + c*a ≤ c*b) : d = 0 := by
  linarith

end OPH.CrossedClocks
