import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

namespace ReciprocalSeam.Row02.StarPair

/-- The outgoing readings on the cut around n lowers sum to -3n.
    dev sums (reading+1)^2 on the cut, other sums every off-cut square.
    Missing slots include both ends of an internal edge. -/
theorem gap (n slots work dev other : ℝ)
    (squares : 36 * work = dev + 6 * n - slots + other)
    (trivalent : slots ≤ 3*n) (hd : 0 ≤ dev) (ho : 0 ≤ other) :
    n / 12 ≤ work ∧ (work = n / 12 ↔ slots = 3*n ∧ dev = 0 ∧ other = 0) := by
  constructor
  · linarith
  constructor
  · intro h
    exact ⟨by linarith, by linarith, by linarith⟩
  · rintro ⟨rfl, rfl, rfl⟩
    linarith

/-- Integer writes leave the circulation half odd on the one-cycle chart
    when the initial links are half odd and the final gradient is integral. -/
theorem floor (k : ℤ) : (1:ℝ)/24 ≤ 6*((k:ℝ)+1/2)^2/36 := by
  rcases le_or_gt 0 k with pos|neg
  · have h : 0 ≤ (k:ℝ) := by exact_mod_cast pos
    nlinarith [sq_nonneg (k:ℝ)]
  · have h : (k:ℝ) ≤ -1 := by exact_mod_cast (show k ≤ -1 by omega)
    nlinarith [sq_nonneg ((k:ℝ)+1)]

/-- If the instrument prices everything by the field gap plus a common
    material price, exact doubling cannot determine that price. -/
theorem shift (p k : ℝ) :
    2*p + 8*k = 2*(p+4*k) ∧ (p + 5*k) - (p + 4*k) = k := by
  constructor <;> ring

end ReciprocalSeam.Row02.StarPair
