import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

/-!
A finite comparison on the measured nonnegative line weights. The
trigonometric and clock hypotheses are separate in the method note.
-/
namespace ReciprocalSeam.VacuumBalance

/-- For a line of positive weight a and reflected weight b, the latter
has at least its equilibrium share r. The two filter gains are p and q.
The thermal gain bound applies above the low-frequency interval. -/
theorem line {a b p q r c : ℝ}
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (balance : (a+b)*r ≤ b)
    (band : 1/2 ≤ c)
    (gain : c < 24/25 → 10 ≤ r*q) :
    20 * (24/25 * (a+b) - c*(a+b)) ≤ a*p + b*q := by
  have hab := add_nonneg ha hb
  have h1 := mul_nonneg ha hp
  have h2 := mul_nonneg hb hq
  by_cases hot : c < 24/25
  · have transfer := mul_le_mul_of_nonneg_right balance hq
    have floor := mul_le_mul_of_nonneg_left (gain hot) hab
    have limit := mul_le_mul_of_nonneg_right band hab
    linarith only [h1, transfer, floor, limit, hab]
  · linarith only [mul_le_mul_of_nonneg_right (le_of_not_gt hot) hab, h1, h2]

/-- Summing the line comparison permits arbitrary frequencies and weights
within the given support. -/
theorem thermal {ι : Type*} (s : Finset ι) (a b p q r c : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, 0 ≤ b i)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ i ∈ s, 0 ≤ q i)
    (balance : ∀ i ∈ s, (a i+b i)*r i ≤ b i)
    (band : ∀ i ∈ s, 1/2 ≤ c i)
    (gain : ∀ i ∈ s, c i < 24/25 → 10 ≤ r i*q i) :
    20 * (24/25 * (∑ i ∈ s, (a i+b i)) - ∑ i ∈ s, c i*(a i+b i)) ≤
      ∑ i ∈ s, (a i*p i + b i*q i) := by
  rw [Finset.mul_sum, ← Finset.sum_sub_distrib, Finset.mul_sum]
  exact Finset.sum_le_sum fun i hi =>
    line (ha i hi) (hb i hi) (hp i hi) (hq i hi) (balance i hi) (band i hi) (gain i hi)

/-- Ground comparison on the same support with no reflected component. -/
theorem ground {ι : Type*} (s : Finset ι) (a p : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (passband : ∀ i ∈ s, p i ≤ 1) :
    ∑ i ∈ s, a i*p i ≤ ∑ i ∈ s, a i := by
  exact Finset.sum_le_sum fun i hi => mul_le_of_le_one_right (ha i hi) (passband i hi)

/-- One-sided error bars suffice. -/
theorem reject {s m n sUpper mLower nUpper : ℝ}
    (hs : s ≤ sUpper) (hm : mLower ≤ m) (hn : n ≤ nUpper)
    (decision : sUpper < 20 * (24/25*mLower - nUpper)) :
    ¬ 20 * (24/25*m - n) ≤ s := by
  linarith

end ReciprocalSeam.VacuumBalance

namespace ReciprocalSeam.VacuumBalance

/-- A measured common phase in the two bounds lets the same comparison
work for any positive action unit. The fixed optical response is separate. -/
theorem calibrated {ι : Type*} (s : Finset ι) (weight factor : ι → ℝ)
    {phase lower observed upper : ℝ} (hn : 0 ≤ lower) (hp : lower ≤ phase)
    (hw : ∀ i ∈ s, 0 ≤ weight i)
    (hf : ∀ i ∈ s, 1 ≤ factor i)
    (hu : observed ≤ upper)
    (gap : upper < lower * ∑ i ∈ s, weight i) :
    observed < phase * ∑ i ∈ s, weight i * factor i := by
  have h := Finset.sum_nonneg hw
  have compare : (∑ i ∈ s, weight i) ≤ ∑ i ∈ s, weight i * factor i :=
    Finset.sum_le_sum fun i hi => le_mul_of_one_le_right (hw i hi) (hf i hi)
  exact (hu.trans_lt gap).trans_le (mul_le_mul hp compare h (hn.trans hp))

end ReciprocalSeam.VacuumBalance
