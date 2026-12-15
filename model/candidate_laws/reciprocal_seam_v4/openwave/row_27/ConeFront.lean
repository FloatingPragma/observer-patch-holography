import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Three directional comparisons of a spherical light cone in a fixed
reference frame. The direction cosines and clock and ruler calibration
are inputs. A conformal factor drops out of all the null equations. -/

namespace ReciprocalSeam.ConeFront

open Filter Topology

def j (a c d μ : ℝ) : ℝ := a + 2*μ*c + μ^2*d

variable {a c d e μ : ℝ}

/-- At unit blank speed, v² + t J = 1 near the event gives this speed
slope. J is the contraction on the moving ray, needed only at the blank. -/
theorem speed {v J : ℝ → ℝ} {dv dJ : ℝ}
    (hv : HasDerivAt v dv 0) (hj : HasDerivAt J dJ 0)
    (unit : v 0 = 1) (direction : J 0 = j a c d μ)
    (front : ∀ᶠ t in 𝓝 (0 : ℝ), v t * v t + t * J t = 1) :
    dv = -j a c d μ / 2 := by
  have ray := (hv.mul hv).add ((hasDerivAt_id' (0 : ℝ)).mul hj)
  have flat := (hasDerivAt_const (0 : ℝ) (1 : ℝ)).congr_of_eventuallyEq
    (f₁ := fun t => v t * v t + t * J t) front
  have slope := ray.unique flat
  rw [unit, direction] at slope
  linarith only [slope]

theorem recover (a c d : ℝ) :
    j a c d 0 = a ∧
    (j a c d 1 - j a c d (-1)) / 4 = c ∧
    (j a c d 1 + j a c d (-1)) / 2 - j a c d 0 = d := by
  unfold j
  exact ⟨by ring, by ring, by ring⟩

/-- Apply to coefficient differences. e bounds each contraction error. -/
theorem error (middle : |j a c d 0| ≤ e) (outgoing : |j a c d 1| ≤ e)
    (incoming : |j a c d (-1)| ≤ e) :
    |a| ≤ e ∧ |c| ≤ e / 2 ∧ |d| ≤ 2 * e := by
  rw [(recover a c d).1] at middle
  obtain ⟨lo, hi⟩ := abs_le.mp middle
  obtain ⟨lo₁, hi₁⟩ := abs_le.mp outgoing
  obtain ⟨lo₂, hi₂⟩ := abs_le.mp incoming
  unfold j at lo₁ hi₁ lo₂ hi₂
  refine ⟨middle, abs_le.mpr ⟨?_, ?_⟩, abs_le.mpr ⟨?_, ?_⟩⟩ <;> linarith

/-- Any two prescribed cosines admit a nonzero perturbation invisible
at both. It is visible at every third, distinct cosine. -/
theorem two_miss (u v : ℝ) :
    ∃ a c : ℝ, j a c 1 u = 0 ∧ j a c 1 v = 0 ∧
      ∀ w : ℝ, w ≠ u → w ≠ v → j a c 1 w ≠ 0 := by
  have factor (w : ℝ) :
      j (u*v) (-(u+v)/2) 1 w = (w-u)*(w-v) := by unfold j; ring
  refine ⟨u*v, -(u+v)/2, ?_, ?_, ?_⟩
  · rw [factor, sub_self, zero_mul]
  · rw [factor, sub_self, mul_zero]
  · intro w hu hv
    rw [factor]
    exact mul_ne_zero (sub_ne_zero.mpr hu) (sub_ne_zero.mpr hv)

assert_no_sorry speed
assert_no_sorry recover
assert_no_sorry error
assert_no_sorry two_miss

end ReciprocalSeam.ConeFront
