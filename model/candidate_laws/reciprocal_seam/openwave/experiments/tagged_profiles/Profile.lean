import Mathlib.Tactic

namespace ReciprocalSeam.TaggedProfile

/-- The two shell polynomials in units of e/3. A detector accepts every
port at range r with weight x^r, where 0 < x < 1. -/
theorem both_apertures_positive (x : ℝ) (hx : 0 < x) (h1 : x < 1) :
    0 < 1-x ∧ 0 < 2*x-3*x^2+x^3 := by
  have factor : 2*x-3*x^2+x^3 = x*(1-x)*(2-x) := by ring
  rw [factor]
  constructor
  · linarith
  · exact mul_pos (mul_pos hx (by linarith)) (by linarith)

/-- An independently oriented product at a single gateway gives a mixed
contact saving bounded by the mean of its two like-product savings, for
the unit-load contrast and the positive stock-coincidence term. -/
theorem contact_mixing (a b dotAA dotAB dotBB : ℝ)
    (hs : 0 ≤ dotAA - 2*dotAB + dotBB) :
    2*(33*a*b/2 + dotAB/2) ≤
      (33*a*a/2 + dotAA/2) + (33*b*b/2 + dotBB/2) := by
  nlinarith [sq_nonneg (a-b)]

end ReciprocalSeam.TaggedProfile
