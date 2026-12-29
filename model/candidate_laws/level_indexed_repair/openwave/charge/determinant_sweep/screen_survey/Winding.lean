import Mathlib.Tactic

namespace OPH.ScreenSurvey

/-- Rechoosing a reciprocal side calibration by a third of a turn preserves
    the observed change of register on a single payment. Angles in sixths. -/
theorem same_lane (k l third : ℤ) : (3 + 2 * (k - l) + 2 * third) % 2 = 1 := by
  omega

theorem opposite_link (k l third : ℤ) :
    ((3 + 2 * (k - l) + 2 * third) + (3 + 2 * (l - k) - 2 * third)) % 6 = 0 := by
  omega

/-- Three angles per triangular home. The sum of the corner deficits in
    sixths is twice six on a closed triangular sphere. -/
theorem screen_total (v e f : ℤ) (euler : v - e + f = 2) (inc : 3*f = 2*e) :
    6*v - 3*f = 12 := by omega

/-- Each of the twelve five-valent corners is positive or negative. In a
    partition into pairs, m pairs have opposite signs and t pairs are both
    negative. A reciprocal comparison closes on the whole sphere. -/
theorem parity_from_pairs (m t w : ℤ) (closes : 6*w = 12 - 2*(m + 2*t)) :
    w % 2 = m % 2 := by omega

/-- Reversing three signs leaves the cube of every measured circuit
    unchanged in the constructed link field and lowers its winding by one.
    This lemma checks the latter implication for arbitrary initial winding. -/
theorem triple_change (w w' : ℤ) (change : 6*w' = 6*w - 2*3) :
    w' = w - 1 := by omega

end OPH.ScreenSurvey
