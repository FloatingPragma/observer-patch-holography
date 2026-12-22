import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.ScalarOverlap

open scoped BigOperators

/-- Any sharp-address amplitude read is insensitive to an overall phase. -/
theorem sharp_read_phase (amplitude phase : ℂ) (unit : Complex.normSq phase = 1) :
    Complex.normSq (phase * amplitude) = Complex.normSq amplitude := by
  rw [Complex.normSq_mul, unit, one_mul]

private theorem difference_sq (u v : ℂ) :
    Complex.normSq (u-v) =
      Complex.normSq u + Complex.normSq v - 2 * (star u * v).re := by
  simp [Complex.normSq_apply, Complex.mul_re]
  ring

/-- The independent common-reference overlap and the charge splitter rate
determine the opposite-address echo on normalized complete records. -/
theorem opposite_from_overlap {Record : Type*} [Fintype Record]
    (left right : Record → ℂ) (q : ℝ)
    (normLeft : (∑ r, Complex.normSq (left r)) = 1)
    (normRight : (∑ r, Complex.normSq (right r)) = 1) :
    (∑ r, (q * (1-q)) * Complex.normSq (left r - right r)) =
      2 * q * (1-q) * (1 - ∑ r, (star (left r) * right r).re) := by
  rw [← Finset.mul_sum]
  simp only [difference_sq, Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum,
    normLeft, normRight]
  ring

end OPH.MamenasVisser.ScalarOverlap
