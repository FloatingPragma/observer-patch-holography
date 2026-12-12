import Mathlib.Algebra.Order.Field.Rat
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

namespace ReciprocalSeam.SiblingFlight

/-- For an exponentially timed comparison the observed arrival fraction p and
signed quadrature means x,y satisfy the three averaged equations. The gain j
and bias d include the scale of the waiting time. -/
structure ClockedRead (j d p x y : ℚ) : Prop where
  real_port : x = d * y
  imaginary_port : y = j * (1 - 2 * p) - d * x
  occupied : 2 * p = j * y

theorem recovery {j d p x y : ℚ} (r : ClockedRead j d p x y) (hj : j ≠ 0) :
    y ≠ 0 ∧ 2 * p / y = j ∧ x / y = d := by
  have hy : y ≠ 0 := by
    intro h
    obtain ⟨a, b, c⟩ := r
    rw [h, mul_zero] at a c
    rw [h, a, c] at b
    simp at b
    exact hj b.symm
  exact ⟨hy, (div_eq_iff hy).2 r.occupied, (div_eq_iff hy).2 r.real_port⟩

theorem bias_sign {j d p x y : ℚ} (r : ClockedRead j d p x y) :
    ClockedRead j (-d) p (-x) y := by
  obtain ⟨a, b, c⟩ := r
  exact ⟨by rw [a, neg_mul], by rw [neg_mul_neg]; exact b, c⟩

/-- At a shared timer scale the ratio of inverse exchange rates loses the
clock conversion. The statement makes no identification with a rest mass. -/
theorem common_timer (u l t : ℚ) (hu : u ≠ 0) (hl : l ≠ 0) (ht : t ≠ 0) :
    (1 / (u*t)) / (1 / (l*t)) = l/u := by field_simp

/-- The measured birth work w and a positive total s do not bound the
fraction belonging to the neutral, even if the parent s+w is calibrated. -/
theorem indistinguishable_split (s w f : ℚ) (hs : 0 < s) (hf : 0 < f) (h : f < 1) :
    0 < f*s ∧ 0 < (1-f)*s ∧ s+w - (f*s + (1-f)*s) = w ∧ (f*s)/s = f := by
  exact ⟨mul_pos hf hs, mul_pos (sub_pos.mpr h) hs, by ring, mul_div_cancel_right₀ f hs.ne'⟩

end ReciprocalSeam.SiblingFlight
