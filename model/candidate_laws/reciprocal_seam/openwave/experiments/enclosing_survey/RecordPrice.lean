import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-!
An accepted source word has three equally available masks at a vacancy
and two otherwise. Compare any common stock prior across the three offers.
The energy calibration, continuation and assigning a horizon cost are
independent questions.
-/
namespace RecordPrice

open Finset Real

/-- Conditional probability of the original vacancy. W is the weight
of one accepted offer with a vacancy, Z the total accepted weight. -/
theorem vacancy (W Z x y : ℝ) (hZ : 0 < Z) (first : x*Z = W)
    (three : y*Z = W+W+W) : y = 3*x := by
  apply mul_right_cancel₀ hZ.ne'
  linarith

/-- The equality distribution for 21 vacancy and 84 other accepted
words can be made with a common prior. A vacancy has weight q and the
other six stocks have weight (1-q)/6. The second stock is uniform. -/
theorem attaining_prior (x q : ℝ) (hx : 0 < x) (h : 3*x < 1)
    (prior : q*(1-x) = 2*x) :
    0 < q ∧ q < 1 ∧ q = x*(2+q) ∧ (1-q) = (1-3*x)*(2+q)/2 := by
  have hq : 0 < q := pos_of_mul_pos_left (by linarith : 0 < q*(1-x)) (by linarith)
  have hu : q < 1 := by
    apply lt_of_mul_lt_mul_right (show q*(1-x) < 1*(1-x) by linarith) (by linarith)
  exact ⟨hq, hu, by linarith, by linarith⟩

/-- Exact log-sum lower bound for a measured group. The equalizing
distribution q has a constant likelihood ratio on this group. -/
theorem group_price {I : Type*} [Fintype I]
    (p q u : I → ℝ) (k : ℝ) (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 < q i)
    (mass : ∑ i, p i = ∑ i, q i)
    (ratio : ∀ i, log (q i) - log (u i) = k) :
    (∑ i, p i)*k ≤ ∑ i, p i*(log (p i)-log (u i)) := by
  have cell (i : I) :
      p i*k + (p i - q i) ≤ p i*(log (p i)-log (u i)) := by
    rw [← ratio i]
    rcases (hp i).eq_or_lt with h | h
    · rw [← h]
      linarith [hq i]
    · have hl := log_le_sub_one_of_pos (div_pos (hq i) h)
      rw [log_div (hq i).ne' h.ne'] at hl
      have hs := mul_le_mul_of_nonneg_right hl h.le
      rw [sub_mul, sub_mul, div_mul_cancel₀ _ h.ne'] at hs
      linarith
  have h := sum_le_sum (s := univ) fun i _ => cell i
  simp only [sum_add_distrib, sum_sub_distrib, mass, sub_self, add_zero] at h
  rw [sum_mul]
  exact h

/-- First-order displacement D in the mask probability. The full
score Z is mean zero with P(vacancy)=1/5 and conditional mean score
15D on that group. Its square has the following exact remainder. -/
theorem projected {I : Type*} [Fintype I] (p z v : I → ℝ) (d : ℝ)
    (mass : ∑ i, p i = 1) (centred : ∑ i, p i*z i = 0)
    (vac : ∑ i, p i*v i = 1/5)
    (square : ∑ i, p i*(v i)^2 = 1/5)
    (gain : ∑ i, p i*z i*v i = 3*d) :
    ∑ i, p i*(z i-(75*d/4)*(v i-1/5))^2 =
      ∑ i, p i*(z i)^2 - 225*d^2/4 := by
  have step (i : I) :
      p i*(z i-(75*d/4)*(v i-1/5))^2 =
       p i*(z i)^2 - (75*d/2)*(p i*z i*v i) + (15*d/2)*(p i*z i)
        + (75*d/4)^2*(p i*(v i)^2) - (1125*d^2/8)*(p i*v i)
        + (15*d/4)^2*p i := by ring
  simp only [step, sum_add_distrib, sum_sub_distrib, ← mul_sum,
    centred, gain, mass, vac, square]
  ring

/-- The complete stock-prior gain is at most two sevenths of the
mask gain. Here E is twice the leading relative entropy. -/
theorem stock_bound (d E : ℝ) (residual : 0 ≤ E-225*d^2/4) :
    d^2 ≤ (2/7)*(14/225)*E := by linarith

assert_no_sorry vacancy
assert_no_sorry attaining_prior
assert_no_sorry group_price
assert_no_sorry projected
assert_no_sorry stock_bound

end RecordPrice
