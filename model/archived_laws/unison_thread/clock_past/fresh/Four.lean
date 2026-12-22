import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
Four B closes in Thread L3-1663001. Set u = t - r and v = t + r.
Use the proper unit and origin of the geodesic axis A. The geometric
interpretation, calibration F ≥ 1 from null convergence, and identification
of a B step with one proper unit are conditional inputs as in Ticks.lean.
The exterior legs use the squared proper-time budget Δτ² ≤ Δu Δv.
On the middle leg the weaker bound Δτ ≤ Δt suffices.

Four positive opportunities alone force at least one extra axis
comparison under those inputs. The final contradiction invokes order
reflection only for the two specified absent comparisons.
-/

namespace Thread.Four

/-- Supporting line of the unit proper-time budget at (2, 1/2).
Interchanging x and y gives the line at (1/2, 2). -/
theorem tangent {x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (product : 1 ≤ x * y) : 4 ≤ x + 4 * y := by
  have bound : 16 ≤ (x + 4 * y) ^ 2 := by
    nlinarith only [product, sq_nonneg (x - 4 * y)]
  by_contra! small
  have pos : 0 < x + 4 * y + 4 := by linarith
  nlinarith only [bound, mul_pos (sub_pos.mpr small) pos]

/-- Optional derivation of the middle time bound from the same squared
budget for the 93 consecutive proper-time units from 16 to 109. -/
theorem middle {x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (product : 93 ^ 2 ≤ x * y) : 186 ≤ x + y := by
  have bound : 186 ^ 2 ≤ (x + y) ^ 2 := by
    nlinarith only [product, sq_nonneg (x - y)]
  by_contra! small
  have pos : 0 < x + y + 186 := by linarith
  nlinarith only [bound, mul_pos (sub_pos.mpr small) pos]

variable {u15 v15 u16 v16 u109 v109 u110 v110 : ℝ}

/-- First exterior leg. A:6 can reach B:15, A:8 can reach B:16. -/
theorem first (p : 6 ≤ u15) (q : 8 ≤ u16)
    (x : 0 ≤ u16 - u15) (y : 0 ≤ v16 - v15)
    (area : 1 ≤ (u16 - u15) * (v16 - v15)) :
    v15 + 17 / 2 ≤ u16 + v16 := by
  linarith [tangent x y area]

/-- Last exterior leg. B:109 can reach A:119, B:110 can reach A:121. -/
theorem last (p : v109 ≤ 119) (q : v110 ≤ 121)
    (x : 0 ≤ u110 - u109) (y : 0 ≤ v110 - v109)
    (area : 1 ≤ (u110 - u109) * (v110 - v109)) :
    u109 + v109 ≤ u110 + 237 / 2 := by
  have line := tangent y x (by rw [mul_comm]; exact area)
  linarith

/-- The strict one-sided bounds at the inner two closes. -/
theorem inner (a : v15 + 17 / 2 ≤ u16 + v16)
    (b : u109 + v109 ≤ u110 + 237 / 2)
    (noEarly : 25 < v15) (noLate : u110 < 101) :
    67 / 2 < u16 + v16 ∧ u109 + v109 < 439 / 2 := by
  constructor <;> linarith

/-- A directly testable disjunction. A metric satisfying the positive
inputs has B:15 → A:25 or A:101 → B:110, possibly both. -/
theorem extra (p : 6 ≤ u15) (q : 8 ≤ u16)
    (r : v109 ≤ 119) (s : v110 ≤ 121)
    (x : 0 ≤ u16 - u15) (y : 0 ≤ v16 - v15)
    (start : 1 ≤ (u16 - u15) * (v16 - v15))
    (x' : 0 ≤ u110 - u109) (y' : 0 ≤ v110 - v109)
    (stop : 1 ≤ (u110 - u109) * (v110 - v109))
    (ticks : 186 ≤ (u109 - u16) + (v109 - v16)) :
    76 ≤ u110 - v15 ∧ (v15 ≤ 25 ∨ 101 ≤ u110) := by
  have gap : 76 ≤ u110 - v15 := by
    linarith [first p q x y start, last r s x' y' stop]
  refine ⟨gap, ?_⟩
  rcases le_total v15 25 with h | h
  · exact Or.inl h
  · exact Or.inr (by linarith)

/-- No exact fit preserving the two negative comparisons as well. -/
theorem impossible (p : 6 ≤ u15) (q : 8 ≤ u16)
    (r : v109 ≤ 119) (s : v110 ≤ 121)
    (x : 0 ≤ u16 - u15) (y : 0 ≤ v16 - v15)
    (start : 1 ≤ (u16 - u15) * (v16 - v15))
    (x' : 0 ≤ u110 - u109) (y' : 0 ≤ v110 - v109)
    (stop : 1 ≤ (u110 - u109) * (v110 - v109))
    (ticks : 186 ≤ (u109 - u16) + (v109 - v16))
    (noEarly : 25 < v15) (noLate : u110 < 101) : False := by
  obtain ⟨left, right⟩ := inner (first p q x y start) (last r s x' y' stop) noEarly noLate
  linarith

assert_no_sorry tangent
assert_no_sorry middle
assert_no_sorry first
assert_no_sorry last
assert_no_sorry inner
assert_no_sorry extra
assert_no_sorry impossible

end Thread.Four
