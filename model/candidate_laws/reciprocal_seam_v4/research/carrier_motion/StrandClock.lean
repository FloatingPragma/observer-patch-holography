import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.StrandClock

/-- The common factor in the two dephased masses cancels in the log ratio. -/
theorem common_ratio (a b : ℝ) : (a/6) / (b/6) = a/b := by
  rw [div_div_div_cancel_right₀ (show (6:ℝ) ≠ 0 by norm_num)]

/-- Read the quadrature component with the projected coefficients.
There are six permutations of three colours and two with a chosen
colour at a specified slot. -/
theorem projected (weak other joint : ℝ) (h : weak + other = 0) :
    6 * weak / 36 = weak / 6 ∧
    2 * other / 36 = - weak / 18 ∧
    2 * joint / 36 = joint / 18 := by
  constructor
  · ring
  constructor
  · linarith
  · ring

/-- A yes event with probability p followed by a coin with bias f
has signed expectation pf when the no branch uses a fair coin. -/
theorem random_sign (p f : ℝ) :
    2 * (p * ((1+f)/2) + (1-p)/2) - 1 = p*f := by ring

/-- A separated list of possible two-angle reports has at most one
member in a ball of calibrated radius about the measured report. -/
theorem one_date {I X : Type*} (d : X → X → ℝ) (v : I → X)
    (x : X) (i j : I) (e : ℝ)
    (separate : ∀ a b, a ≠ b → (307:ℝ)/10000 < d (v a) (v b))
    (triangle : d (v i) (v j) ≤ d (v i) x + d (v j) x)
    (hi : d (v i) x ≤ e) (hj : d (v j) x ≤ e)
    (bound : e ≤ 234/100000 + 8192 * (12/10000000)) : i = j := by
  by_contra h
  linarith [separate i j h]

assert_no_sorry common_ratio
assert_no_sorry projected
assert_no_sorry random_sign
assert_no_sorry one_date

end ReciprocalSeamV4.StrandClock
