import Mathlib.Algebra.Group.Commute.Basic
import Mathlib.Algebra.Ring.Defs

namespace OPH.MamenasVisser.ArrivalLedger

/-- The source herald, retained gateway, and cold arrival preserve
the clock effect on every individually recorded branch. -/
theorem clock_on_complete_word {R : Type*} [Monoid R]
    (clock emission gateway pickup : R)
    (source : Commute clock emission) (pass : Commute clock gateway)
    (collect : Commute clock pickup) :
    Commute clock ((pickup * gateway) * emission) :=
  (collect.mul_right pass).mul_right source

/-- After a projective read discloses which of two orthogonal clock
lines was occupied, its off-diagonal detector component vanishes. -/
theorem disclosed_line_removes_phase {R : Type*} [Ring R]
    (lower upper material : R) (orthogonal : lower * upper = 0) :
    lower * (lower * material * lower + upper * material * upper) * upper = 0 := by
  have first : lower * (lower * material * lower) * upper = 0 := by
    calc
      _ = (lower * (lower * material)) * (lower * upper) := by simp only [mul_assoc]
      _ = 0 := by rw [orthogonal, mul_zero]
  have second : lower * (upper * material * upper) * upper = 0 := by
    calc
      _ = (lower * upper) * (material * upper * upper) := by simp only [mul_assoc]
      _ = 0 := by rw [orthogonal, zero_mul]
  rw [mul_add, add_mul, first, second, zero_add]

end OPH.MamenasVisser.ArrivalLedger
