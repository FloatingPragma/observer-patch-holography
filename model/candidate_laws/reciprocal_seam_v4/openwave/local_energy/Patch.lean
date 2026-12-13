import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Scalar identities in the local field argument. Symmetric symbols are
evaluated on real phase-space coordinates. The operator reduction, the
geometry and the hypotheses about reachable preparations are separate. -/

namespace ReciprocalSeam.LocalEnergy.Patch

theorem translated (x t b r w : ℝ) :
    (t-w)^2 - t^2 - (2-r)*x*((t-w)-t) + ((x+t-w)-(x+t))*b =
    -2*t*w + w^2 + ((2-r)*x-b)*w := by ring

theorem reduction (x t b r w k : ℝ) :
    ((2-r)*x-t-b)*w + k - (-2*t*w + w^2 + ((2-r)*x-b)*w) =
    t*w-w^2+k := by ring

/-- The mixed derivative comparison can also be read as a finite
    difference on two arbitrary scalar directions. -/
theorem affine (L P f g : ℝ → ℝ)
    (eq : ∀ x t, x*L t + f t = t*P x + g x) (x t : ℝ) :
    L t = L 0 + t * (P 1-P 0) ∧ P x = P 0 + x * (L 1-L 0) := by
  constructor
  · linarith [eq 1 t, eq 0 t, eq 1 0, eq 0 0]
  · linarith [eq x 1, eq x 0, eq 0 1, eq 0 0]

theorem rank_one (a b u v : ℝ) :
    (a*u)*(b*v)-(a*v)*(b*u) = 0 := by ring

/-- The first three responses invert the first three moments. -/
theorem moments (a b c : ℝ) :
    2*a-(2*a-b) = b ∧ (3*a-4*b+c)+5*a-4*(2*a-b) = c := by
  constructor <;> ring

/-- The conditional comparison keeps the control and tested intervals apart. -/
theorem resolved (joint third : ℝ)
    (h : joint ≤ 0.33013 + 0.001) (c : 1/3 - 0.001 ≤ third) :
    joint + 0.0012 < third := by linarith

assert_no_sorry translated
assert_no_sorry reduction
assert_no_sorry affine
assert_no_sorry rank_one
assert_no_sorry moments
assert_no_sorry resolved

end ReciprocalSeam.LocalEnergy.Patch
