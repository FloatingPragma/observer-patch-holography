import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-!
A finite entropy payment for a binary report. Energy-preserving scores come
from a separate measurement. No dynamics or launch selection is postulated.
-/

set_option autoImplicit false

namespace FixedEnergy

open Finset Real

variable {I : Type*} [Fintype I]

noncomputable def D (p u : I → ℝ) : ℝ :=
  ∑ i, p i * (log (p i) - log (u i))

theorem gibbs_strict {p q : ℝ} (hp : 0 ≤ p) (hq : 0 < q) (hne : p ≠ q) :
    0 < p * (log p - log q) - p + q := by
  rcases hp.eq_or_lt with h | h
  · rw [← h]
    simpa using hq
  · have hl := log_lt_sub_one_of_pos (div_pos hq h)
      (mt (div_eq_one_iff_eq h.ne').mp (Ne.symm hne))
    rw [log_div hq.ne' h.ne'] at hl
    have hs := mul_lt_mul_of_pos_right hl h
    rw [sub_mul, sub_mul, div_mul_cancel₀ _ h.ne'] at hs
    linarith

/-- Strict finite information projection, including alternative probabilities
with zero entries. The log ratio of q to u is a matched report. -/
theorem closest (p q u : I → ℝ) (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 < q i)
    (mass : ∑ i, p i = ∑ i, q i)
    (matched : ∑ i, (p i - q i) * (log (q i) - log (u i)) = 0)
    (hne : p ≠ q) : D q u < D p u := by
  have pos : 0 < ∑ i, (p i * (log (p i) - log (q i)) - p i + q i) := by
    apply sum_pos'
    · intro i _
      by_cases h : p i = q i
      · simp [h]
      · exact (gibbs_strict (hp i) (hq i) h).le
    · obtain ⟨i, h⟩ := Function.ne_iff.mp hne
      exact ⟨i, mem_univ i, gibbs_strict (hp i) (hq i) h⟩
  have cell (i : I) : p i * (log (p i) - log (q i)) =
      p i * (log (p i) - log (u i)) - q i * (log (q i) - log (u i)) -
      (p i - q i) * (log (q i) - log (u i)) := by ring
  simp only [cell, sum_add_distrib, sum_sub_distrib, mass, matched, sub_zero,
    sub_add_cancel] at pos
  exact sub_pos.mp pos

/-- Paying only for a fixed parity mean uniquely selects the binary tilt.
The result remains true in a smaller family preserving extra prices whenever
the tilted candidate itself preserves them. -/
theorem binary_tilt (p q u s : I → ℝ) (t : ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 < q i) (hu : ∀ i, 0 < u i)
    (sign : ∀ i, s i = 1 ∨ s i = -1)
    (tilt : ∀ i, q i = u i * (1 + t * s i))
    (mass : ∑ i, p i = ∑ i, q i)
    (parity : ∑ i, p i * s i = ∑ i, q i * s i)
    (hne : p ≠ q) : D q u < D p u := by
  let a := (log (1 + t) + log (1 - t)) / 2
  let b := (log (1 + t) - log (1 - t)) / 2
  have cell (i : I) :
      (p i - q i) * (log (q i) - log (u i)) =
      a * (p i - q i) + b * (p i * s i - q i * s i) := by
    have ht : 1 + t * s i ≠ 0 := by
      intro h
      exact (hq i).ne' (by rw [tilt, h, mul_zero])
    have hr : log (q i) - log (u i) = log (1 + t * s i) := by
      rw [tilt, log_mul (hu i).ne' ht]
      ring
    rw [hr]
    dsimp only [a, b]
    rcases sign i with h | h
    · rw [h, mul_one]
      ring
    · rw [h, mul_neg_one, ← sub_eq_add_neg]
      ring
  apply closest p q u hp hq mass _ hne
  simp only [cell, sum_add_distrib, ← mul_sum, sum_sub_distrib, parity, mass,
    sub_self, mul_zero, add_zero]

/-- Once the detector response on the sharp words is calibrated, signed
parity predicts its mean at every binary tilt. -/
theorem reading (u s F : I → ℝ) (t : ℝ) :
    ∑ i, u i * (1 + t * s i) * F i =
      ∑ i, u i * F i + t * ∑ i, u i * s i * F i := by
  rw [mul_sum, ← sum_add_distrib]
  exact sum_congr rfl (fun i _ => by ring)

assert_no_sorry gibbs_strict
assert_no_sorry closest
assert_no_sorry binary_tilt
assert_no_sorry reading
#print axioms gibbs_strict
#print axioms closest
#print axioms binary_tilt
#print axioms reading

end FixedEnergy
