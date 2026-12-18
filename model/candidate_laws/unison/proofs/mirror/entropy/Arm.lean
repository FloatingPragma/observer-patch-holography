import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Util.AssertNoSorry

/-! Scalar ceilings on the retained words. The comparison with the full
operator entropy and the measurement bridge are separate premises. -/

namespace Proofs.Arms

open Real

/-- For a normalized reference with positive masses q, bound each contribution
to entropy by the tangent at q, including p=0. -/
theorem tangent (p q : ℝ) (hp : 0 ≤ p) (hq : 0 < q) :
    -p * log p ≤ -p * log q + q - p := by
  rcases hp.eq_or_lt with rfl | hp
  · simpa using hq.le
  have h := Real.log_le_sub_one_of_pos (div_pos hq hp)
  rw [Real.log_div hq.ne' hp.ne'] at h
  have t := mul_le_mul_of_nonneg_right h hp.le
  rw [sub_mul, sub_mul, div_mul_cancel₀ _ hp.ne'] at t
  linarith

/-- Covers the binary coarse cut and the fine diagonal words, including pairs. -/
theorem ceiling {ι : Type*} [Fintype ι] (p q score : ι → ℝ) (base : ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 < q i) (pt : ∑ i, p i = 1)
    (qt : ∑ i, q i = 1) (link : ∀ i, score i = base + log (q i)) :
    ∑ i, (-p i * log (p i) + p i * score i) ≤ base := by
  calc
    _ ≤ ∑ i, (p i * base + q i - p i) := by
      apply Finset.sum_le_sum
      intro i _
      rw [link]
      linarith [tangent _ _ (hp i) (hq i)]
    _ = _ := by rw [Finset.sum_sub_distrib, Finset.sum_add_distrib,
      ← Finset.sum_mul, pt, qt]; ring

/-- The two inactive alternatives carry half of the same reference weight.
On either cut the reference residual is zero on every trace-preserving variation. -/
theorem bulk_gradient (v n f a g : ℝ) (h : v+n+f=0) :
    -(v*(a+g)+n*a+f*(a+g)) = g*n := by
  linear_combination -(a+g)*h

theorem measured_source (g n w : ℝ) (h : w=3*π*n/2) :
    2*g/(3*π)*w = g*n := by
  rw [h]
  field_simp

/-- A center-only score on vacancy versus occupancy is unchanged by an
N to F transfer. A true calibrated area would need to resolve this tangent. -/
theorem central_obstruction (g t a b : ℝ) :
    g*t + (a*0+b*(t+(-t))) = g*t := by ring

/-- Changing just the joint exposure keeps both local probabilities unchanged. -/
theorem fixed_local (x y t : ℝ) :
    t*(x+x)-t*(x+y)-t*(y+x)+t*(y+y)=0 := by ring

assert_no_sorry tangent
assert_no_sorry ceiling
assert_no_sorry bulk_gradient
assert_no_sorry measured_source
assert_no_sorry central_obstruction
assert_no_sorry fixed_local

end Proofs.Arms
