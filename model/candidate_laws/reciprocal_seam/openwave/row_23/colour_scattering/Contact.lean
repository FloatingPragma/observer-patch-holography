import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.ColourScattering

/-- A contact of strength l changes a free return a to y. -/
theorem remove_free (a y l : ℝ) (h : y = a + l*a*y)
    (ha : a ≠ 0) (hl : 1-l*a ≠ 0) :
    (y-a)/a^2 = l/(1-l*a) := by
  rw [div_eq_div_iff (pow_ne_zero 2 ha) hl]
  linarith

/-- Half the sum of the two parity responses is an oriented diagonal. -/
noncomputable def diagonal (e o t u : ℝ) : ℝ :=
  ((1-t-u)*(1 + (1-t-u)*e) - (t-u)*(1-(t-u)*o))/2

theorem difference (e f o p t u : ℝ) :
    diagonal e o t u - diagonal f p t u =
      ((e-f)*(1-t-u)^2 + (o-p)*(t-u)^2)/2 := by
  unfold diagonal
  ring

/-- Whatever fraction of attempted coincidences reflects back to the
same order, a noncrossing reference leaves a strictly positive gap. -/
theorem noncrossing (A B t : ℝ) (ha : 0 < A) (hb : 0 < B) :
    A*B/(2*(A+B)) ≤ (A*(1-t)^2+B*t^2)/2 := by
  rw [div_le_iff₀ (by linarith : 0 < 2*(A+B))]
  nlinarith [sq_nonneg ((A+B)*t-A)]

theorem tie (A B t u : ℝ) (ha : 0 < A) (hb : 0 < B)
    (h : A*(1-t-u)^2+B*(t-u)^2 = 0) :
    t = 1/2 ∧ u = 1/2 := by
  have h1 : (1-t-u)^2 = 0 := by
    have h2 := mul_nonneg hb.le (sq_nonneg (t-u))
    by_contra hn
    have hp := mul_pos ha (lt_of_le_of_ne (sq_nonneg (1-t-u)) (Ne.symm hn))
    linarith
  have h2 : (t-u)^2 = 0 := by
    rw [h1, mul_zero, zero_add] at h
    exact (mul_eq_zero.mp h).resolve_left hb.ne'
  have h3 : 1-t-u = 0 := sq_eq_zero_iff.mp h1
  have h4 : t-u = 0 := sq_eq_zero_iff.mp h2
  constructor <;> linarith

end ReciprocalSeam.ColourScattering
