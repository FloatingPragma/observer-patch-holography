import Mathlib.Algebra.BigOperators.Field
import Mathlib.Tactic

namespace OPH.SwitchedSourceExposure

/-- In one externally specified exposure, independent draws have product weights.
The signed reading can have any mean. This is a positive pair statistic if the
weights are probabilities; it needs no zero-mean assumption. -/
theorem two_draw_variance {ι : Type*} [Fintype ι] (w z : ι → ℝ)
    (norm : ∑ i, w i = 1) :
    (∑ i, ∑ j, w i * w j * (z i - z j)^2) / 2 =
      (∑ i, w i * z i ^ 2) - (∑ i, w i * z i)^2 := by
  have expand (i j : ι) :
      w i * w j * (z i - z j)^2 =
        (w i * z i^2) * w j - (2 * (w i * z i)) * (w j * z j) +
          w i * (w j * z j^2) := by ring
  simp only [expand, Finset.sum_add_distrib, Finset.sum_sub_distrib,
    ← Finset.mul_sum, ← Finset.sum_mul, norm, mul_one, one_mul]
  ring

/-- A detector with one identical outcome in the pure and mixed experiments
has a single estimate on both. At least half their variance difference remains
as an absolute error on one. -/
theorem tied_reading_error (estimate d : ℝ) :
    d^2/8 ≤ max |estimate| |estimate - d^2/4| := by
  have a := le_max_left |estimate| |estimate - d^2/4|
  have b := le_max_right |estimate| |estimate - d^2/4|
  have c := le_abs_self estimate
  have e := neg_le_abs (estimate - d^2/4)
  linarith

end OPH.SwitchedSourceExposure
