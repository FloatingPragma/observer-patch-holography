import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

set_option autoImplicit false
namespace ReciprocalSeam.Camera

/-- Cauchy against an arbitrary trial voltage. No boundary condition on the field. -/
theorem gradient (total moved fixed voltage drop : ℝ)
    (split : total = moved + fixed)
    (dual : drop^2 ≤ fixed * voltage) :
    moved * voltage ≤ total * voltage - drop^2 := by
  rw [split, add_mul]
  linarith

/-- The squared frequency factor for the second wait increases up to 9. -/
theorem second (x : ℝ) (hx : x ≤ 9) : x*(36-x) ≤ 9*27 := by
  nlinarith [mul_nonneg (show 0 ≤ 9-x by linarith) (show 0 ≤ 27-x by linarith)]

/-- b is the bias of the two-outcome response. h is the overlap of the
two pointer amplitudes. The price and exchange readings use both answers. -/
theorem window (b h neutral positive score : ℝ)
    (small : 19 < 26*b) (large : 16*b^2 < 15) (pos : 0 ≤ h)
    (pointer : h^2 + b^2 = 1)
    (neutralMeter : 108 * neutral = 19 - 26*b)
    (positiveMeter : 108 * positive = 7 - 20*b)
    (contrast : 3 * score = 20 + 4*h) :
    neutral < 0 ∧ positive < 0 ∧ 7 < score := by
  have : 1 < 4*h := by
    by_contra! bad
    nlinarith [mul_nonneg pos (show 0 ≤ 1-4*h by linarith)]
  constructor
  · linarith
  constructor <;> linarith

/-- A classical instrument with an additional sharp memory loses the
crossing comparisons even if its printed probabilities are identical. -/
theorem stored (score : ℝ) (recorded : 81*score = 648-108) : score < 7 := by
  linarith

end ReciprocalSeam.Camera
