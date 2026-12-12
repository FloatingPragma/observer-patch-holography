import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Algebra after the conditional contour and information inequalities.
The graph, probability and physical memory assumptions are separate. -/
namespace ReciprocalSeam.Frontier
set_option autoImplicit false

theorem available {N near lost used : ℝ} (size : 2*near < N/100000)
    (cover : lost ≤ 299*N/100000) (reach : N-2*near-lost ≤ used) :
    997*N/1000 < used := by linarith

theorem excess {N m info memory : ℝ} (pos : 0 < N)
    (reach : 997*N/1000 ≤ m) (placements : 79628*m/100000 ≤ info)
    (bound : memory ≤ 40774206035*N/100000000000) :
    38614*N/100000 < info-memory := by linarith

theorem inaccurate {N m info memory penalty : ℝ} (pos : 0 < N)
    (reach : 997*N/1000 ≤ m) (placements : 79628*m/100000 ≤ info)
    (bound : memory ≤ 40774206035*N/100000000000)
    (loss : info - memory ≤ penalty)
    (small : penalty ≤ 38714*m/100000) : False := by linarith

theorem rate {S z N : ℝ} (pos : 0 < z)
    (budget : 79389116*N/100000000 ≤ S) (horizon : S*z < 3*3.141593) :
    79389116*N/100000000*z < 3*3.141593 := by
  have h := mul_le_mul_of_nonneg_right budget pos.le
  linarith

assert_no_sorry available
assert_no_sorry excess
assert_no_sorry inaccurate
assert_no_sorry rate
end ReciprocalSeam.Frontier
