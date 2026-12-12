import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
Two adjacent local records at one frequency give a cosine moment.
A pointwise approximation transfers to the complete finite packet.
The spectral gap and the approximation bound are separate inputs.
-/
set_option autoImplicit false

namespace LocalPulse

open Finset Real

theorem cosine (x d : ℝ) (nonzero : cos d ≠ 0) :
    (cos (x+d)/cos d + cos (x-d)/cos d)/2 = cos x := by
  rw [cos_add, cos_sub]
  field_simp
  ring

/-- Every positive frequency of the h=1/3 step. -/
theorem mode (x l : ℝ) (angle : cos x = 1-l/18) :
    (3*sin x)^2 = l*(1-l/36) := by
  nlinarith [show sin x ^ 2 = 1 - (1-l/18)^2 by
    rw [← angle]
    linarith [sin_sq_add_cos_sq x]]

/-- A constant signed impulse has no weight in any retained moment. -/
theorem eliminate {I : Type*} [Fintype I] (w : I → ℝ) (a : ℝ) :
    ∑ i, w i * (a-a) = 0 := by simp

/-- A unit pair has spectral mass at most two. -/
theorem transfer {I : Type*} [Fintype I] (p f g : I → ℝ)
    (pos : ∀ i, 0 ≤ p i) (mass : ∑ i, p i ≤ 2)
    {ε : ℝ} (eps : 0 ≤ ε) (gap : ∀ i, |f i-g i| ≤ ε) :
    |(∑ i, p i*f i) - (∑ i, p i*g i)| ≤ 2*ε := by
  simp_rw [← sum_sub_distrib, ← mul_sub]
  refine (abs_sum_le_sum_abs _ _).trans ?_
  calc
    ∑ i, |p i * (f i - g i)| ≤ ∑ i, p i*ε := by
      apply sum_le_sum
      intro i _
      rw [abs_mul, abs_of_nonneg (pos i)]
      exact mul_le_mul_of_nonneg_left (gap i) (pos i)
    _ = (∑ i, p i)*ε := by rw [sum_mul]
    _ ≤ 2*ε := mul_le_mul_of_nonneg_right mass eps

/-- Nonnegative path costs keep the exponential response Lipschitz. -/
private theorem expDiff {a x y : ℝ} (ha : 0 ≤ a) (hx : 0 ≤ x) :
    exp (-a*x) - exp (-a*y) ≤ a*|x-y| := by
  have upper : exp (-a*x) ≤ 1 := exp_le_one_iff.mpr
    (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr ha) hx)
  have tangent := mul_le_mul_of_nonneg_left
    (add_one_le_exp (-a*y - (-a*x))) (exp_pos (-a*x)).le
  rw [← exp_add, show -a*x + (-a*y - -a*x) = -a*y by ring] at tangent
  have first := mul_le_mul_of_nonneg_left
    (neg_le_abs (x-y)) (mul_nonneg ha (exp_pos (-a*x)).le)
  have last := mul_le_mul_of_nonneg_left upper (mul_nonneg ha (abs_nonneg (x-y)))
  linarith

/-- Transfer a uniform cost error to the signed centroid acceleration.
    The radial offsets and both lists of path costs use the same corners. -/
theorem accelerationError {I : Type*} [Fintype I] (r k l : I → ℝ)
    {a ε : ℝ} (ha : 0 ≤ a) (hk : ∀ i, 0 ≤ k i) (hl : ∀ i, 0 ≤ l i)
    (err : ∀ i, |k i - l i| ≤ ε) :
    |(-(∑ i, r i * exp (-a*k i)) / 12) - (-(∑ i, r i * exp (-a*l i)) / 12)| ≤
      (∑ i, |r i|) * (a * ε) / 12 := by
  have signs (x y : ℝ) : -x - -y = -(x - y) := by ring
  rw [← sub_div, signs, abs_div, abs_neg, abs_of_pos (by norm_num : (0:ℝ) < 12)]
  apply div_le_div_of_nonneg_right _ (by norm_num)
  simp_rw [← sum_sub_distrib, ← mul_sub]
  refine (abs_sum_le_sum_abs _ _).trans ?_
  rw [sum_mul]
  apply sum_le_sum
  intro i _
  rw [abs_mul]
  apply mul_le_mul_of_nonneg_left _ (abs_nonneg _)
  refine le_trans ?_ (mul_le_mul_of_nonneg_left (err i) ha)
  refine abs_le.mpr ⟨?_, expDiff (y := l i) ha (hk i)⟩
  have h := expDiff (y := k i) ha (hl i)
  rw [abs_sub_comm] at h
  linarith

assert_no_sorry accelerationError
#print axioms accelerationError
assert_no_sorry cosine
assert_no_sorry mode
assert_no_sorry eliminate
assert_no_sorry transfer
#print axioms cosine
#print axioms mode
#print axioms eliminate
#print axioms transfer
end LocalPulse
