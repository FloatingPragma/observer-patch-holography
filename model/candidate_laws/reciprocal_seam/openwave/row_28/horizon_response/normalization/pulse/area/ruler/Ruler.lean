import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-! Absolute scale from a two-sided fixed-volume comparison.
Entropy is in nats. All lengths below are in Planck units. -/
namespace ReciprocalSeam.PulseRuler
set_option autoImplicit false

def contrast (t x y z : ℝ) := y - x - t * (z - x)

/-- Unit probability at the middle word versus the two anchors
in proportions 1−t and t. The log probabilities are p,q,r. -/
theorem three_words (t S a b c p q r u v w offset gain : ℝ)
    (hv : contrast t u v w = 0)
    (ha : contrast t a b c ≠ 0)
    (left : S*a-p = offset + gain*u)
    (middle : S*b-q = offset + gain*v)
    (right : S*c-r = offset + gain*w) :
    S = contrast t p q r / contrast t a b c := by
  apply (eq_div_iff ha).mpr
  unfold contrast at *
  linear_combination middle - (1-t)*left - t*right + gain*hv

/-- Even a large common entropy at the three stations cancels.
Any new register correcting a positive discrepancy needs spread
at least as large as that discrepancy. -/
theorem register_spread (t S a p l m r lo hi : ℝ)
    (ht : 0 ≤ t) (hu : t ≤ 1)
    (hl : l ≤ hi) (hm : lo ≤ m) (hr : r ≤ hi)
    (balance : S*a-p+contrast t l m r = 0) :
    S*a-p ≤ hi-lo := by
  unfold contrast at balance
  nlinarith only [hm, balance, mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr hl),
                   mul_nonneg ht (sub_nonneg.mpr hr)]

/-- The area of the half-radius sector in Planck areas fixes
the horizon entropy and curvature with no cell count. -/
theorem half_radius (S A R2 y2 K p : ℝ)
    (entropy : S=p*R2) (half : 4*y2=R2)
    (face : 5*A=p*y2) (curvature : K*R2=1) :
    S=20*A ∧ 20*(3*K)*A=3*p := by
  constructor
  · linear_combination entropy - 4*face - p*half
  · linear_combination 12*K*face + 3*K*p*half + 3*p*curvature

assert_no_sorry three_words
assert_no_sorry register_spread
assert_no_sorry half_radius
end ReciprocalSeam.PulseRuler
