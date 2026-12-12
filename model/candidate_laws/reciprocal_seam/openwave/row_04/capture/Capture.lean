import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.OW04.Capture

open Finset

/-- All receiver translations with the same opening and read times
have one complex multiplier per mode times real coefficients. -/
theorem common {ι : Type} (s : Finset ι) (u v a b : ι → ℝ) :
    ∑ j ∈ s, ((u j * a j) * (v j * b j) - (v j * a j) * (u j * b j)) = 0 := by
  exact sum_eq_zero fun i _ => by ring

/-- In the finite product decomposition of a measure-prepare output,
x+i y is the overlap with the vector after conjugating the first factor.
The success probability may be included in the nonnegative weight. -/
theorem noCapture {ι : Type} (s : Finset ι) (w x y : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) :
    -(∑ i ∈ s, w i * ((x i)^2 + (y i)^2)) ≤ 0 := by
  apply neg_nonpos.mpr
  exact sum_nonneg fun i hi => mul_nonneg (hw i hi) (add_nonneg (sq_nonneg _) (sq_nonneg _))

/-- One local flag before and after the private sign correction.
The arguments are the two signs associated with a bra and a ket. -/
theorem erase (a b : ℝ) (ha : a^2 = 1) (hb : b^2 = 1) :
    (1 + (a*a)*(b*b))/2 = 1 := by
  rw [← pow_two, ← pow_two b, ha, hb]
  ring

assert_no_sorry common
assert_no_sorry noCapture
assert_no_sorry erase
end ReciprocalSeam.OW04.Capture
