import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Sharp reciprocal range for one pair of stationary endpoints.
The directed lag inequalities and the two path sums are premises.
The attaining line placement may identify other stations. It need
not attain the bounds for all pairs at once. -/

namespace Shuttle.Beacon.Range

variable {ι : Type*}

/-- A station's coordinate on the witness line. -/
noncomputable def x (g h : ι → ℝ) (i : ι) : ℝ := (g i - h i) / 2

/-- Add this constant to that station's local clock label. -/
noncomputable def b (g h : ι → ℝ) (i : ι) : ℝ := -(g i + h i) / 2

/-- Check one directed leg. The same functions work on every leg
where both potential increments are bounded by its recorded lag. -/
theorem feasible {g h : ι → ℝ} {i j : ι} {L : ℝ}
    (hg : g j - g i ≤ L) (hh : h j - h i ≤ L) :
    |x g h j - x g h i| ≤ L + b g h j - b g h i := by
  unfold x b
  exact abs_le.mpr ⟨by linarith, by linarith⟩

/-- Tight potential increments on the two directed paths attain
half the sum at the selected endpoints. -/
theorem attained {g h : ι → ℝ} {A B : ι} {F R : ℝ}
    (forward : g B - g A = F) (reverse : h A - h B = R)
    (hf : 0 ≤ F) (hr : 0 ≤ R) :
    |x g h B - x g h A| = (F + R) / 2 := by
  have eq : x g h B - x g h A = (F + R) / 2 := by unfold x; linarith
  rw [eq, abs_of_nonneg (by linarith)]

/-- All offsets cancel in the round-trip inequality. The two path
bounds can come from different transported signs. -/
theorem upper {D F R bA bB : ℝ}
    (forward : D ≤ F + bB - bA) (reverse : D ≤ R + bA - bB) :
    2 * D ≤ F + R := by
  linarith

assert_no_sorry feasible
assert_no_sorry attained
assert_no_sorry upper
#print axioms feasible
#print axioms attained
#print axioms upper

end Shuttle.Beacon.Range
