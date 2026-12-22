import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Ring.Int.Parity
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Reading a common odd bill from move and hold replies

Use the same weights for the two replies to each accepted comparison.
All cases must have the same bill, inverse price β and uniform error
bound ε. The comparison law and the support of the bill are separate
physical inputs. These are bounds for probabilities, before sampling.
-/

namespace OPH.Duet.Bill

open Real

def Band (β ε : ℝ) (C : ℤ) (move hold : ℝ) : Prop :=
  exp (β*C/2 - ε) * hold ≤ move ∧ move ≤ exp (β*C/2 + ε) * hold

variable {β ε : ℝ} {C : ℤ}

/-- The sums may be unnormalized. Dividing both by a common positive
total does not change the ratio. -/
theorem pooled {ι : Type*} (S : Finset ι) (w move hold : ι → ℝ)
    (weights : ∀ i ∈ S, 0 ≤ w i)
    (cases : ∀ i ∈ S, Band β ε C (move i) (hold i)) :
    Band β ε C (∑ i ∈ S, w i * move i) (∑ i ∈ S, w i * hold i) := by
  unfold Band
  constructor
  · rw [Finset.mul_sum]
    refine Finset.sum_le_sum ?_
    intro i hi
    rw [mul_left_comm]
    exact mul_le_mul_of_nonneg_left (cases i hi).1 (weights i hi)
  · rw [Finset.mul_sum]
    refine Finset.sum_le_sum ?_
    intro i hi
    rw [mul_left_comm]
    exact mul_le_mul_of_nonneg_left (cases i hi).2 (weights i hi)

noncomputable def estimate (β move hold : ℝ) : ℝ := 2 * log (move / hold) / β

variable {move hold : ℝ}

theorem error (price : 0 < β) (seen : 0 < hold)
    (band : Band β ε C move hold) :
    |estimate β move hold - (C : ℝ)| ≤ 2*ε / β := by
  have lower := (le_div_iff₀ seen).mpr band.1
  have upper := (div_le_iff₀ seen).mpr band.2
  have pos := (exp_pos _).trans_le lower
  have lo := (le_log_iff_exp_le pos).mpr lower
  have hi := (log_le_iff_le_exp pos).mpr upper
  have form : estimate β move hold - (C : ℝ) =
      (2 * log (move / hold) - β*C) / β := by
    rw [sub_div, mul_comm β (C : ℝ), mul_div_cancel_right₀ _ price.ne']
    rfl
  rw [form, abs_div, abs_of_pos price]
  apply div_le_div_of_nonneg_right _ price.le
  exact abs_le.mpr ⟨by linarith, by linarith⟩

theorem within_one (price : 0 < β) (small : ε < β/2) (seen : 0 < hold)
    (band : Band β ε C move hold) :
    |estimate β move hold - (C : ℝ)| < 1 :=
  (error price seen band).trans_lt ((div_lt_iff₀ price).mpr (by linarith))

/-- Negative refunds and positive payments use the same decoding rule. -/
theorem unique (price : 0 < β) (small : ε < β/2) (seen : 0 < hold)
    (band : Band β ε C move hold) (odd : Odd C) (D : ℤ) (other : Odd D) :
    |estimate β move hold - (D : ℝ)| < 1 ↔ D = C := by
  have own := within_one price small seen band
  constructor
  · intro h
    obtain ⟨l, u⟩ := abs_lt.mp own
    obtain ⟨l', u'⟩ := abs_lt.mp h
    have a : D - C < 2 := by
      exact_mod_cast (show (D : ℝ) - C < 2 by linarith)
    have b : C - D < 2 := by
      exact_mod_cast (show (C : ℝ) - D < 2 by linarith)
    rw [Int.odd_iff] at odd other
    omega
  · rintro rfl
    exact own

assert_no_sorry pooled
assert_no_sorry error
assert_no_sorry within_one
assert_no_sorry unique

end OPH.Duet.Bill
