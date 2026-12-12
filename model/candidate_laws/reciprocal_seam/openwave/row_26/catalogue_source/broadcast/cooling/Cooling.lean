import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Necessary amplitude bounds for two groups of unit kicks.
The radial characteristic and displacement algebra are derived in NOTE.md. -/
namespace ReciprocalSeam.CatalogueSource.Cooling
set_option autoImplicit false

/-- The bound uses 1 + 2 μ ≤ 51/50, exp(2 A²) ≥ 1 + 2 A².
    r includes the second group's orientation. -/
theorem small (a b r : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (bound : (1 + 2 * a ^ 2) * r ≤ 51 / 50)
    (cool : a ^ 2 + b ^ 2 - 2 * a * b * r < 0) :
    0 < a ∧ a < 1 / 10 ∧ 0 < b ∧ b < 21 / 100 := by
  have dab : 0 < a * b := by
    rcases (mul_nonneg ha hb).eq_or_lt with h|h
    · nlinarith [sq_nonneg a, sq_nonneg b, congrArg (· * r) h]
    · exact h
  have hr : 1 < r := by
    by_contra! he
    nlinarith [mul_nonneg dab.le (sub_nonneg.mpr he), sq_nonneg (a - b)]
  have hab : 1 + 2 * a ^ 2 < 51 / 50 := by
    nlinarith [mul_nonneg (sq_nonneg a) (sub_nonneg.mpr hr.le)]
  have amax : a < 1 / 10 := by nlinarith
  have rmax : r ≤ 51 / 50 := by
    nlinarith [mul_nonneg (sq_nonneg a) (show 0 ≤ r by linarith)]
  have al : 0 < a := ha.lt_of_ne (fun h => by rw [← h] at dab; simp at dab)
  have bl : 0 < b := hb.lt_of_ne (fun h => by rw [← h] at dab; simp at dab)
  have gap : b < 2 * a * r := by
    by_contra! he
    nlinarith [mul_nonneg hb (sub_nonneg.mpr he), sq_nonneg a]
  exact ⟨al, amax, bl, by nlinarith [mul_nonneg ha (sub_nonneg.mpr rmax)]⟩

/-- Each group smaller than two kicks would have norm zero or > 3/10. -/
theorem minimum (a b r : ℝ) (n m : ℕ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (bound : (1 + 2 * a ^ 2) * r ≤ 51 / 50)
    (na : n < 2 → a = 0 ∨ 3 / 10 < a)
    (mb : m < 2 → b = 0 ∨ 3 / 10 < b)
    (cool : a ^ 2 + b ^ 2 - 2 * a * b * r < 0) : 4 ≤ n + m := by
  obtain ⟨l,u,v,w⟩ := small a b r ha hb bound cool
  have hn : 2 ≤ n := by
    by_contra! h
    rcases na h with h|h <;> linarith
  have hm : 2 ≤ m := by
    by_contra! h
    rcases mb h with h|h <;> linarith
  exact Nat.add_le_add hn hm

assert_no_sorry small
assert_no_sorry minimum
end ReciprocalSeam.CatalogueSource.Cooling
