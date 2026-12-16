import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A common emission term cancels between two echo paths.
The optical clock and the interpretation of a count as an arrival bin
are hypotheses. The numerical endpoint checks are separate. -/

namespace ReciprocalSeam.EchoScale

/-- n, f denote remaining optical time at the two returns, in
local units at each send. r rescales the first pair to the second.
The offset at each send can be different but applies to both paths. -/
theorem two_paths {r near far u v n f p q : ℝ}
    (n₁ : n = u-near) (f₁ : f = u-far)
    (n₂ : p = v-r*near) (f₂ : q = v-r*far) :
    r*(n-f) = p-q := by
  rw [n₁, f₁, n₂, f₂]
  ring

/-- After multiplication by z^4, near lies in [z²,z³)
and far in [1,z). -/
theorem bins {z r n f p q : ℝ}
    (expands : 1 < z) (positive : 0 < r)
    (earlyNear : z^2 ≤ n) (earlyFar : f < z)
    (lateNear : p < z^3) (lateFar : 1 ≤ q)
    (clock : r*(n-f) = p-q) :
    r*z < z^2+z+1 := by
  apply lt_of_mul_lt_mul_right _ (sub_nonneg.mpr expands.le)
  have a : r*(z^2-z) < r*(n-f) :=
    mul_lt_mul_of_pos_left (by linarith only [earlyNear, earlyFar]) positive
  rw [clock] at a
  linarith only [a, lateNear, lateFar]

/-- On a prompt path the optical length alone is constant. After
multiplication by z^4 the time of flight is in (z^4-z,z^4-1]. -/
theorem prompt {z r f q : ℝ} (expands : 1 < z) (positive : 0 < r)
    (short : z^4-z < f) (long : q ≤ z^4-1) (clock : r*f=q) :
    r*z*(z^2+z+1) < z^3+z^2+z+1 := by
  apply lt_of_mul_lt_mul_right _ (sub_nonneg.mpr expands.le)
  have a := mul_lt_mul_of_pos_left short positive
  rw [clock] at a
  linarith only [a, long]

assert_no_sorry two_paths
assert_no_sorry bins
assert_no_sorry prompt
end ReciprocalSeam.EchoScale
