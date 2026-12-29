import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace AnnularFunding

/-- On opening 1504, x, y, z are the readings on the three distinct annular
preparation records. The two equalities are 16 times their observed covariances
with the separately recorded centered marks of core homes 2 and 4. -/
theorem constant_of_componentwise_zero_covariance (x y z : ℝ)
    (atHomeTwo : y - z = 0) (atHomeFour : 4*x - y - 3*z = 0) :
    x = y ∧ y = z := by
  constructor <;> linarith

end AnnularFunding
