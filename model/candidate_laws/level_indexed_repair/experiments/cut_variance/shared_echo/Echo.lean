import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace OPH.SharedEcho

/-- All send and receive events are put at the affine date of their local
credit. The earlier reply precedes the new request in 45's book, while
66's entire two-credit dwell lies inside 45's one-credit round trip.
Even free clock zeros and nonnegative (possibly zero) flight times fail. -/
theorem no_affine_credit_dates (x y a b : ℝ) (positive : 0 < b)
    (earlierAnswer : y ≤ x + a) (newRequest : x + 2*a ≤ y + b)
    (laterAnswer : y + 3*b ≤ x + 3*a) : False := by
  linarith

/-- A one-credit turnaround plus the same events forces three exact coincidences
in this affine-date model. Any strictly positive delay excludes it. -/
theorem one_dwell_saturation (x y a b : ℝ)
    (earlierAnswer : y ≤ x + a) (newRequest : x + 2*a ≤ y + b)
    (laterAnswer : y + 2*b ≤ x + 3*a) :
    a = b ∧ y = x + a := by
  constructor <;> linarith

end OPH.SharedEcho
