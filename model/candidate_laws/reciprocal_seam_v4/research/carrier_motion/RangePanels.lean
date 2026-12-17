import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RangePanels

/-- A one-dimensional summand in the paired squared-distance contrast.
Subtract two reports at both ends of the measured change. -/
theorem difference (a b p q : ℝ) :
    ((p-a)^2 - (q-a)^2) - ((p-b)^2 - (q-b)^2) =
      2 * (b-a) * (p-q) := by ring

/-- Positive projected cross variation forbids a direction in which either
panel has no change. -/
theorem both_visible {n : ℕ} (x y : Fin n → ℝ)
    (h : 0 < ∑ i, x i * y i) :
    (∃ i, x i ≠ 0) ∧ (∃ j, y j ≠ 0) := by
  constructor
  · by_contra! none
    simp [none] at h
  · by_contra! none
    simp [none] at h

/-- A disagreement bound as a fraction of total projected variation
is equivalent to a lower bound on relative cross variation. -/
theorem normalized (x y c r : ℝ) :
    2*c > r*(x+y) ↔ x+y-2*c < (1-r)*(x+y) := by
  constructor <;> intro h <;> linarith

/-- The three perturbation terms are the two first-order errors and the
product of errors. Cauchy-Schwarz supplies their individual bounds. -/
theorem robust (main d1 d2 d3 X Y a b : ℝ)
    (a1 : -(a*Y) ≤ d1) (a2 : -(b*X) ≤ d2) (a3 : -(a*b) ≤ d3)
    (margin : a*Y + b*X + a*b < main) :
    0 < main + d1 + d2 + d3 := by linarith

/-- A sum over all ordered changes cancels a common bias in each stream. -/
theorem paired_total {n : ℕ} (x y : Fin n → ℝ) :
    (∑ i, ∑ j, (x i - x j) * (y i - y j)) =
      2 * ((n : ℝ) * (∑ i, x i * y i) - (∑ i, x i) * ∑ j, y j) := by
  simp only [sub_mul, mul_sub, Finset.sum_sub_distrib,
    ← Finset.mul_sum, ← Finset.sum_mul, Finset.sum_const,
    Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  have h1 : (∑ i, x i * ((n:ℝ) * y i)) = (n:ℝ) * (∑ i, x i * y i) := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => by ring
  rw [h1]
  ring

assert_no_sorry difference
assert_no_sorry both_visible
assert_no_sorry normalized
assert_no_sorry robust
assert_no_sorry paired_total

end ReciprocalSeamV4.RangePanels
