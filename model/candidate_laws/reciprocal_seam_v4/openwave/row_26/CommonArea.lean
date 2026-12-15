import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Three conditional means in the symmetric, mixed and alternating sectors.
The two calibrated response equations are inputs. Substitute log 2 and
log 3 for x and y. No physical area identification is inferred here. -/

namespace ReciprocalSeam.CommonArea

variable {s m a x y S M A : ℝ}

/-- The two slopes fix both differences, leaving a common additive offset. -/
theorem contrasts (binary : (5*s - 4*m - a) / 3 = x)
    (ternary : (-20*s + 40*m - 20*a) / 9 = y) :
    s - a = x + 3*y/10 ∧ m - a = x/2 + 3*y/8 := by
  constructor <;> linarith only [binary, ternary]

/-- The blank weights are the sector dimensions divided by 27. -/
noncomputable def mean (s m a : ℝ) : ℝ := (10*s + 16*m + a) / 27

/-- Between-sector variance, written in differences from the last mean. -/
noncomputable def spread (d e : ℝ) : ℝ := (160*(d-e)^2 + 10*d^2 + 16*e^2) / 27^2

/-- S, M and A are the three conditional raw second moments. -/
theorem variance (s m a S M A : ℝ) :
    mean S M A - (mean s m a)^2 =
      spread (s-a) (m-a) + mean (S-s^2) (M-m^2) (A-a^2) := by
  unfold mean spread
  ring

/-- Within-sector noise cannot reduce the forced spread. -/
theorem lower (binary : (5*s - 4*m - a) / 3 = x)
    (ternary : (-20*s + 40*m - 20*a) / 9 = y)
    (hs : s^2 ≤ S) (hm : m^2 ≤ M) (ha : a^2 ≤ A) :
    spread (x + 3*y/10) (x/2 + 3*y/8) ≤ mean S M A - (mean s m a)^2 := by
  obtain ⟨h₁, h₂⟩ := contrasts binary ternary
  rw [variance, h₁, h₂]
  exact le_add_of_nonneg_right (show 0 ≤ mean (S-s^2) (M-m^2) (A-a^2) by
    unfold mean
    linarith only [hs, hm, ha])

assert_no_sorry contrasts
assert_no_sorry variance
assert_no_sorry lower

end ReciprocalSeam.CommonArea
