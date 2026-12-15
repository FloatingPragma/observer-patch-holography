import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The finite clock weighting, and the last implications within the two-response
hypothesis in sky_clock.md. No assertion of physical response or area calibration. -/

namespace ReciprocalSeam.SkyClock

theorem marked {ι : Type*} (s : Finset ι) (t f : ι → ℝ) (c w u : ℝ)
    (h : 2*w*u = c) :
    w * (∑ i ∈ s, u * (2*t i) * f i) = c * (∑ i ∈ s, t i * f i) := by
  rw [Finset.mul_sum, Finset.mul_sum, ← h]
  exact Finset.sum_congr rfl (fun i _ => by ring)

/-- Dilation covariance in the single-weight class. -/
theorem weight (g : ℝ → ℝ) (cov : ∀ a s : ℝ, 0 < a → 0 < s → g (a*s) = a*g s)
    (base : g (1/2) = 1) (s : ℝ) (hs : 0 < s) : g s = 2*s := by
  have h := cov (2*s) (1/2) (by linarith) (by norm_num)
  rwa [show 2*s*(1/2) = s by ring,base,mul_one] at h

def mass (r a b : ℝ) := b+(a-b)*r^2
def inward (r a b : ℝ) := a+2*(b-a)*r^2

theorem shell {a b T p : ℝ} (outside : b ≤ a)
    (volume : T ≤ (1-p)*a+p*b) (optics : (a+b)/2 ≤ T) (lever : 1/2 < p) :
    a = T ∧ b = T := by
  have slip : a = b := by
    by_contra ne
    have := mul_pos (sub_pos.mpr lever) (sub_pos.mpr (lt_of_le_of_ne outside (Ne.symm ne)))
    nlinarith
  subst a
  have bound : T ≤ b := by
    calc
      T ≤ (1-p)*b+p*b := volume
      _ = b := by ring
  constructor <;> linarith

theorem boost {a b r z : ℝ} (rest : 0 ≤ a-b)
    (tangent : 0 ≤ (4*r^2-z^2)*(a-b)) (motion : 4*r^2 < z^2) : a = b := by
  by_contra h
  have p : 0 < a-b := lt_of_le_of_ne rest (Ne.symm (sub_ne_zero.mpr h))
  exact (mul_neg_of_neg_of_pos (sub_neg.mpr motion) p).not_ge tangent

theorem reading {a b T : ℝ} (same : a = b) (strength : (a+b)/2 = T) (r : ℝ) :
    mass r a b = T ∧ inward r a b = T := by
  have ha : a = T := by linarith
  unfold mass inward
  rw [← same, ha]
  constructor <;> ring

assert_no_sorry marked
assert_no_sorry weight
assert_no_sorry shell
assert_no_sorry boost
assert_no_sorry reading

end ReciprocalSeam.SkyClock
