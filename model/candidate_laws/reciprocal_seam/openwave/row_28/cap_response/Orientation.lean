import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A clock common to a two-dimensional probe family and an exact
symmetry control. The link to a geometric clock is a separate hypothesis. -/

namespace ReciprocalSeam.CapResponse

/-- A symmetric form commuting with a proper nontrivial planar rotation
of nonzero sine is scalar. Use its 11 and 12 commutator entries. -/
theorem rotation (a b d c s : ℝ) (hs : s ≠ 0)
    (diag : a*c + b*s = c*a - s*b)
    (off : -(a*s) + b*c = c*b - s*d) :
    b = 0 ∧ a = d := by
  constructor
  · apply mul_right_cancel₀ hs
    linarith
  · apply mul_right_cancel₀ hs
    linarith

/-- The probe rotation is an independent check. Even allowing a 3%
relative change of each response leaves two disjoint intervals. -/
theorem split (x y : ℝ) (hx : 0.870294 * 0.97 ≤ x) (hy : y ≤ 0.815861 * 1.03) :
    y < x := by linarith

/-- For a positive contraction form of norm at most one half, use
the measured scale on the current trial plus twice all later trials.
The scalar telescope needs no orthogonality of the trials. -/
theorem telescope (diagonal cross rest weight approx error : ℝ)
    (h : |(diagonal + 2*cross) - weight*approx| ≤ error) :
    |(diagonal + 2*cross + rest) - (weight*approx + rest)| ≤ error := by
  simpa only [add_sub_add_right_eq_sub] using h

assert_no_sorry rotation
assert_no_sorry split
assert_no_sorry telescope
end ReciprocalSeam.CapResponse
