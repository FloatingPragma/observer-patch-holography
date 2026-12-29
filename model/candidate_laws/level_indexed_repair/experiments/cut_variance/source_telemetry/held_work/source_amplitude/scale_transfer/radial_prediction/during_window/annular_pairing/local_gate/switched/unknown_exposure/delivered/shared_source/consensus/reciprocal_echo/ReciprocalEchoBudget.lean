import Mathlib.Tactic

namespace OPH.ReciprocalEchoCalibration

/-- In each orientation a single sender interval encloses a sequence of
turnaround intervals. Each station is allowed its own shortest and longest
tick durations in any proposed common causal dating. -/
theorem two_enclosures {a b A B w u v : ℝ}
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hw : 0 ≤ w)
    (hforward : w*b ≤ u*A) (hbackward : w*a ≤ v*B) :
    w^2 * (a*b) ≤ (u*v) * (A*B) := by
  have h := mul_le_mul hforward hbackward (mul_nonneg hw ha)
    (le_trans (mul_nonneg hw hb) hforward)
  nlinarith only [h]

/-- Even with arbitrary phase inside every displayed credit bin, receiving
eight extra ticks inside a sender's two-tick gap, in both directions, is
incompatible with a fixed positive width per observer. -/
theorem no_constant_bin_widths {a b : ℝ} (hb : 0 < b)
    (outward : 7*b ≤ 3*a) (returning : 7*a ≤ 3*b) : False := by
  linarith

/-- If the credit changes at the receipt itself, the eight full remote
intervals fit inside at most two sender intervals, in each direction.
At least one station must admit intervals spanning a factor of four. -/
theorem eight_receipts {a b A B : ℝ}
    (outward : 8*b ≤ 2*A) (returning : 8*a ≤ 2*B) :
    4*a ≤ A ∨ 4*b ≤ B := by
  by_contra! h
  linarith

end OPH.ReciprocalEchoCalibration
