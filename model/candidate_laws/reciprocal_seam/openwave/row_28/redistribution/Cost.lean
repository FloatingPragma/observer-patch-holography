import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.ClosedCost

/-- On the weighted contrasts, subtracting the weighted mean and differencing
against the fourth bin undoes that subtraction. -/
theorem inverse_entry {a b y t u v : ℝ} (ha : a ≠ 0) (hb : b ≠ 0)
    (first : u = a*(y-t)) (last : v = -b*t) : u/a-v/b = y := by
  rw [first,last,neg_mul,mul_div_cancel_left₀ _ ha,neg_div,mul_div_cancel_left₀ _ hb]
  ring

theorem excess (a b m : ℝ) (ha : 0 ≤ a) :
    0 ≤ a*b^2 - (2*m*(a*b) - a*m^2) := by
  linarith only [mul_nonneg ha (sq_nonneg (b-m))]

/-- The constrained radial displacement and a tangential redistribution
are orthogonal in the dual reading. d is the total change of the three groups. -/
theorem radial_split {a b c d u v w : ℝ}
    (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0)
    (hs : u+v+w = 0) :
    (d*a+u)^2/a+(d*b+v)^2/b+(d*c+w)^2/c =
    d^2*(a+b+c)+u^2/a+v^2/b+w^2/c := by
  have entry (x y : ℝ) (hx : x ≠ 0) :
      (d*x+y)^2/x = d^2*x+2*d*y+y^2/x := by
    rw [show (d*x+y)^2 = (d^2*x+2*d*y)*x+y^2 by ring, add_div, mul_div_cancel_right₀ _ hx]
  rw [entry a u ha, entry b v hb, entry c w hc]
  have h := congrArg (fun z => 2*d*z) hs
  linarith only [h]

/-- If a proper spatial slice has sectional curvature k, and ex and stress
denote K²-|K|² and κρ, this is the normal Einstein constraint. -/
theorem amplitude {k A Λ π ex stress : ℝ}
    (sphere : k*A = 4*π)
    (constraint : 6*k+ex = 2*Λ+2*stress) :
    Λ*A = 12*π+(ex/2-stress)*A := by
  have h := congrArg (fun x => A*x) constraint
  linarith only [h,sphere]

assert_no_sorry inverse_entry
assert_no_sorry excess
assert_no_sorry radial_split
assert_no_sorry amplitude

end ReciprocalSeam.ClosedCost
