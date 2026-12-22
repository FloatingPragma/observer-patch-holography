import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Stationary ranges from one reference home. The functions g and h
are upper travel budgets along directed paths from and to that home.
Path sums can use different carriers. The chart adds a constant offset
to each local clock label. The explicit witness lies on a single ray,
so distinct homes can have coincident positions. -/

namespace Shuttle.Journeys.Radial

variable {ι : Type*} {g h : ι → ℝ} {o i j : ι}

/-- Half the two directed path lengths. -/
noncomputable def r (g h : ι → ℝ) (i : ι) : ℝ := (g i + h i) / 2

/-- Add this to the local label when the reference offset is zero. -/
noncomputable def b (g h : ι → ℝ) (i : ι) : ℝ := (h i - g i) / 2

/-- A single choice of offsets and coordinates meets every directed
jump bound and attains every radial budget simultaneously. -/
theorem simultaneous {jump : ι → ι → Prop}
    (go : g o = 0) (ho : h o = 0)
    (gn : ∀ i, 0 ≤ g i) (hn : ∀ i, 0 ≤ h i)
    (outbound : ∀ i j, jump i j → g j - g i ≤ 1)
    (inbound : ∀ i j, jump i j → h i - h j ≤ 1) :
    r g h o = 0 ∧ b g h o = 0 ∧
    (∀ i, |r g h i - r g h o| = r g h i) ∧
    (∀ i j, jump i j → |r g h j - r g h i| ≤ 1 + b g h j - b g h i) := by
  have ro : r g h o = 0 := by simp [r, go, ho]
  refine ⟨ro, by simp [b, go, ho], ?_, ?_⟩
  · intro i
    rw [ro, sub_zero, abs_of_nonneg]
    unfold r
    linarith [gn i, hn i]
  · intro i j step
    unfold r b
    exact abs_le.mpr ⟨by linarith [inbound i j step], by linarith [outbound i j step]⟩

variable {D u v z : ℝ}

/-- The offsets drop out of the upper bound for any feasible chart.
Here u is the target offset and z the reference offset. -/
theorem upper (outward : D ≤ g i + u - z) (back : D ≤ h i + z - u) :
    D ≤ r g h i := by
  unfold r
  linarith

/-- A radial shortfall of ε allows at most ε uncertainty in relative offset. -/
theorem offsetBound (outward : D ≤ g i + u - z) (back : D ≤ h i + z - u) :
    |(u - z) - b g h i| ≤ r g h i - D := by
  unfold r b
  exact abs_le.mpr ⟨by linarith, by linarith⟩

theorem forced (outward : D ≤ g i + u - z) (back : D ≤ h i + z - u)
    (maximal : D = r g h i) : u - z = b g h i := by
  have bound := offsetBound outward back
  rw [maximal, sub_self, abs_nonpos_iff, sub_eq_zero] at bound
  exact bound

variable {di dj d : ℝ}

/-- On an outward shortest step, the triangle excess costs at most
twice the radial shortfall at the destination alone. -/
theorem outwardSlack (toI : di ≤ g i + u - z) (fromJ : dj ≤ h j + z - v)
    (step : d ≤ 1 + v - u) (tight : g j - g i = 1) :
    di + d - dj ≤ 2 * (r g h j - dj) := by
  unfold r
  linarith

/-- On a shortest step back, the analogous shortfall is at the source. -/
theorem inwardSlack (toI : di ≤ g i + u - z) (fromJ : dj ≤ h j + z - v)
    (step : d ≤ 1 + v - u) (tight : h i - h j = 1) :
    dj + d - di ≤ 2 * (r g h i - di) := by
  unfold r
  linarith

/-- At saturated endpoints a tight step cannot exceed the radial separation. -/
theorem tightUpper (toI : di ≤ g i + u - z) (fromJ : dj ≤ h j + z - v)
    (step : d ≤ 1 + v - u) (atI : di = r g h i) (atJ : dj = r g h j)
    (tight : g j - g i = 1 ∨ h i - h j = 1) :
    d ≤ |r g h j - r g h i| := by
  rcases tight with t | t
  · exact le_trans (by linarith [outwardSlack toI fromJ step t]) (le_abs_self _)
  · exact le_trans (by linarith [inwardSlack toI fromJ step t]) (neg_le_abs _)

/-- With the reverse triangle inequality, the radial separation is exact. -/
theorem rigid (toI : di ≤ g i + u - z) (fromJ : dj ≤ h j + z - v)
    (step : d ≤ 1 + v - u) (atI : di = r g h i) (atJ : dj = r g h j)
    (tight : g j - g i = 1 ∨ h i - h j = 1) (triangle : |dj - di| ≤ d) :
    d = |r g h j - r g h i| := by
  rw [atI, atJ] at triangle
  exact le_antisymm (tightUpper toI fromJ step atI atJ tight) triangle

assert_no_sorry simultaneous
assert_no_sorry upper
assert_no_sorry offsetBound
assert_no_sorry forced
assert_no_sorry outwardSlack
assert_no_sorry inwardSlack
assert_no_sorry tightUpper
assert_no_sorry rigid
#print axioms simultaneous
#print axioms upper
#print axioms offsetBound
#print axioms forced
#print axioms outwardSlack
#print axioms inwardSlack
#print axioms tightUpper
#print axioms rigid

end Shuttle.Journeys.Radial
