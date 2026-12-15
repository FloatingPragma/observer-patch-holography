import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Equal-speed subtraction on the calibrated branch of crossing_clock.md.
The dispersion, phase model and possible source kernels are hypotheses. -/

namespace ReciprocalSeam.CrossingClock

def shift (a v w c d e : ℝ) : ℝ := a + v + (c + d * e) * w

theorem pair {a v w c d e p f g : ℝ} (hw : w ≠ 0) :
    ((shift a v w c d e + f) - (shift a v (-w) c d (p-e) + g)) / w =
    2*c + d*p + (f-g)/w := by
  unfold shift
  field_simp
  ring

noncomputable def part (j y : ℝ) : ℝ := 8*j*(j^2-2)/(j^4+4+y*j^2)
noncomputable def kernel (n y : ℝ) := part (n-1) y + part (n+1) y

theorem decreasing {j : ℝ} (hj : 2 ≤ j) : part j (65/4) < part j 5 := by
  have p : 0 < j := by linarith
  have q : 0 < j^2-2 := by nlinarith
  unfold part
  exact div_lt_div_of_pos_left (by positivity) (by positivity) (by nlinarith)

/-- Includes the zero term at n=1 and the negative contribution at n=2. -/
theorem separated (n : ℕ) (hn : 0 < n) : kernel n (65/4) < kernel n 5 := by
  obtain rfl | rfl | h : n = 1 ∨ n = 2 ∨ 3 ≤ n := by omega
  · norm_num [kernel, part]
  · norm_num [kernel, part]
  · have hh : (3:ℝ) ≤ n := by exact_mod_cast h
    exact add_lt_add (decreasing (by linarith)) (decreasing (by linarith))

/-- Unknown constant common term cancels, including a shared phase offset. -/
theorem detect {ι : Type*} {s : Finset ι} {p : ι → ℝ} {n : ι → ℕ}
    (h : ∀ i ∈ s, 0 < n i) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hit : ∃ i ∈ s, 0 < p i) (common : ℝ) :
    common + ∑ i ∈ s, p i * kernel (n i) (65/4) <
      common + ∑ i ∈ s, p i * kernel (n i) 5 := by
  obtain ⟨i,hi,pi⟩ := hit
  exact add_lt_add_right (Finset.sum_lt_sum
    (fun j hj => mul_le_mul_of_nonneg_left (separated _ (h j hj)).le (hp j hj))
    ⟨i,hi,mul_lt_mul_of_pos_left (separated _ (h i hi)) pi⟩) _

assert_no_sorry pair
assert_no_sorry separated
assert_no_sorry detect

end ReciprocalSeam.CrossingClock
