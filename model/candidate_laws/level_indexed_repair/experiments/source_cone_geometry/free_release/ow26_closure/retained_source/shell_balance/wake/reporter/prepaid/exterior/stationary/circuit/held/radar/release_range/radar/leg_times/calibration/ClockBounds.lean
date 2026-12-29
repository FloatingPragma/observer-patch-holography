import Mathlib.Tactic
import Mathlib.Data.Real.Sqrt

/-! Order certificates for two observers' receipt intervals on the registered echoes.
The short pair of relay intervals fits inside one anchor interval. The long pair
contains two anchor intervals. No absolute clock or common nominal unit is assumed. -/

namespace OPH.ReceiptEnclosure

/-- Relative window-mean periods differ by more than a factor of two in every
strictly increasing dating. The anchor totals cover one and two intervals. -/
theorem relative_window_change {sRelay sAnchor lRelay lAnchor : ℝ}
    (hS : 0 < sAnchor) (hL : 0 < lAnchor)
    (short : sRelay < sAnchor) (long : lAnchor < lRelay) :
    2 * ((sRelay / 2) / sAnchor) < (lRelay / 2) / (lAnchor / 2) := by
  calc
    2 * ((sRelay / 2) / sAnchor) = sRelay / sAnchor := by ring
    _ < 1 := (div_lt_one hS).2 short
    _ < lRelay / lAnchor := (one_lt_div hL).2 long
    _ = (lRelay / 2) / (lAnchor / 2) := by field_simp

/-- Given positive lower bounds and upper bounds for the two observers'
individual intervals, the product of the two allowed spread factors exceeds 2. -/
theorem spread_product {lowR highR lowA highA sR sA lR lA : ℝ}
    (rpos : 0 < lowR) (apos : 0 < lowA)
    (shortInside : sR < sA) (longOutside : lA < lR)
    (shortR : 2 * lowR ≤ sR) (shortA : sA ≤ highA)
    (longR : lR ≤ 2 * highR) (longA : 2 * lowA ≤ lA) :
    2 * lowR * lowA < highA * highR := by
  have hs : 2 * lowR < highA := shortR.trans_lt (shortInside.trans_le shortA)
  have hl : lowA < highR := by linarith
  have hu : 0 < highA := by linarith
  exact (mul_lt_mul_of_pos_right hs apos).trans (mul_lt_mul_of_pos_left hl hu)

/-- A common relative error allowance around each observer's *own* nominal
period must exceed 3 - 2 sqrt(2), even with unrelated nominal periods. -/
theorem tolerance {r a e : ℝ} (hr : 0 < r) (ha : 0 < a) (he : e < 1)
    (bound : 2 * (r * (1-e)) * (a * (1-e)) < (a * (1+e)) * (r * (1+e))) :
    3 - 2 * Real.sqrt 2 < e := by
  have h : r*a*(2*(1-e)^2) < r*a*((1+e)^2) := by linarith only [bound]
  have h' : 2*(1-e)^2 < (1+e)^2 := by
    by_contra! reversed
    exact (not_lt_of_ge (mul_le_mul_of_nonneg_left reversed (mul_pos hr ha).le)) h
  have sq : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have en : 0 < 3-e := by linarith
  have pos : 0 ≤ 2 * Real.sqrt 2 := by positivity
  by_contra! contra
  have diff : 0 ≤ (3-e - 2*Real.sqrt 2)*(3-e + 2*Real.sqrt 2) :=
    mul_nonneg (by linarith) (by linarith)
  nlinarith

#print axioms relative_window_change
#print axioms spread_product
#print axioms tolerance
end OPH.ReceiptEnclosure
