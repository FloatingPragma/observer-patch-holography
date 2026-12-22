import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

open scoped BigOperators

namespace MamenasVisser.BoundaryFlux

/-- Two self-bank minuses suppress a negative cross-bank sign in the clipped setting. -/
theorem all_three_banks (a b c : ℝ) :
    c * ((1-a)*(1-b)+(1-a)*b+a*(1-b)) = c*(1-a*b) := by ring

/-- A triplet contains its local axis and the two transverse spectral lines. -/
def tripletPurity (b : ℚ) : ℚ := (1-2*b/3)^2 + 2*(b/3)^2

def controlledPurity (t : ℚ) : ℚ :=
  (1/4)^2 * tripletPurity (1/4+t) + (3/4)^2 * tripletPurity (1/4-t/9)

theorem equal_purity_on_opposite_controls (t : ℚ) :
    controlledPurity t = controlledPurity (-t) := by
  unfold controlledPurity tripletPurity
  ring

/-- An ordinary outside stock has identical triplet material in both sectors. -/
theorem equal_cross_overlap (base slope t : ℚ) :
  (1/4)^2 * (base+slope*t) + (3/4)^2 * (base-slope*t/9) =
  (1/4)^2 * base + (3/4)^2 * base := by ring

/-- Sharp, announced reporter recipes implement a finite modular-score detector.
    This identity uses only normalized recipe and native overlap probabilities. -/
theorem sharp_pulse_reads_score (k p : Fin 6 → ℝ) (Z : ℝ) (hZ : Z ≠ 0)
    (h : ∑ i, k i = Z) :
    2*Z*(∑ i, k i/Z*((1-p i)/2)) = Z-∑ i, k i*p i := by
  calc
    _ = ∑ i, (2*Z)*(k i/Z*((1-p i)/2)) := by rw [Finset.mul_sum]
    _ = ∑ i, (k i-k i*p i) := by
      apply Finset.sum_congr rfl
      intro i _
      field_simp
    _ = _ := by rw [Finset.sum_sub_distrib, h]

end MamenasVisser.BoundaryFlux

assert_no_sorry MamenasVisser.BoundaryFlux.all_three_banks
assert_no_sorry MamenasVisser.BoundaryFlux.equal_purity_on_opposite_controls
assert_no_sorry MamenasVisser.BoundaryFlux.equal_cross_overlap
assert_no_sorry MamenasVisser.BoundaryFlux.sharp_pulse_reads_score
