import Mathlib.Tactic
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Util.AssertNoSorry

/-!
# Postdictions on the observation-selected sphere

The subdivision level is a supplied carrier datum. The area and horizon
equalities below are premises about the same set of observer records.
-/

namespace OPH.EinsteinBranch.ObservedSphere

/-- Subdivision ordinal selected by the distance and clock comparison. -/
def level : ℕ := 202

/-- One echosahedron per triangle after uniform fourfold subdivision. -/
def cells (l : ℕ) : ℕ := 20 * 4 ^ l

theorem cells_succ (l : ℕ) : cells (l + 1) = 4 * cells l := by
  simp [cells, pow_succ]
  ring

set_option exponentiation.threshold 512 in
theorem observed_cells : cells level = 5 * 2 ^ 406 := by decide

/-- With one calibrated area per cell, the quarter-area rule gives entropy
in nats if that calibrated whole-screen area belongs to one horizon. -/
theorem horizon_entropy {l : ℕ} {pixel ell area entropy : ℝ}
    (nonzero : ell ≠ 0)
    (area_readback : area = cells l * (pixel * ell ^ 2))
    (entropy_readback : entropy = area / (4 * ell ^ 2)) :
    entropy = cells l * pixel / 4 := by
  rw [entropy_readback, area_readback]
  field_simp

/-- The same entropy, expressed by a de Sitter horizon and by the
calibrated carrier, determines the dimensionless vacuum amplitude. -/
theorem vacuum_amplitude {ell area entropy curvature : ℝ}
    (ell_ne : ell ≠ 0) (curvature_ne : curvature ≠ 0)
    (entropy_readback : entropy = area / (4 * ell ^ 2))
    (horizon_area : area = 12 * Real.pi / curvature) :
    curvature * ell ^ 2 = 3 * Real.pi / entropy := by
  have h : entropy * (curvature * ell ^ 2) = 3 * Real.pi := by
    rw [entropy_readback, horizon_area]
    field_simp
    ring
  have entropy_ne : entropy ≠ 0 := by
    intro hz
    rw [hz, zero_mul] at h
    linarith [Real.pi_pos]
  exact (eq_div_iff entropy_ne).2 (by simpa [mul_comm] using h)

/-- Once the measured area and public-record entropy are the horizon
readings of this carrier, the vacuum amplitude follows from the census. -/
theorem calibrated_level202_amplitude {pixel ell area entropy curvature : ℝ}
    (ell_ne : ell ≠ 0) (curvature_ne : curvature ≠ 0)
    (area_readback : area = cells level * (pixel * ell ^ 2))
    (entropy_readback : entropy = area / (4 * ell ^ 2))
    (horizon_area : area = 12 * Real.pi / curvature) :
    curvature * ell ^ 2 = 3 * Real.pi / (cells level * pixel / 4) := by
  rw [← horizon_entropy ell_ne area_readback entropy_readback]
  exact vacuum_amplitude ell_ne curvature_ne entropy_readback horizon_area

/-- With the separately calibrated matter-to-vacuum ratio at the observer's
present epoch, the flat dust-plus-vacuum clock gives a present rate. -/
theorem present_clock_rate {vacuum ratio measured : ℝ}
    (ratio_nonneg : 0 ≤ ratio)
    (clock_readback : measured = vacuum * Real.sqrt (1 + ratio)) :
    measured ^ 2 = vacuum ^ 2 * (1 + ratio) := by
  rw [clock_readback, mul_pow, Real.sq_sqrt (by linarith)]

/-- Adjacent level rates bracket the interval for the declared calibrated
vacuum-rate family; strict antitonicity excludes all other levels. -/
theorem interval_identifies_level (rate : ℕ → ℝ) (decreasing : StrictAnti rate)
    (lo hi : ℝ) (left : hi < rate (level - 1)) (right : rate (level + 1) < lo)
    (center : lo ≤ rate level ∧ rate level ≤ hi) (k : ℕ) :
    (lo ≤ rate k ∧ rate k ≤ hi) ↔ k = level := by
  constructor
  · intro hk
    by_contra different
    have adjacent : k ≤ level - 1 ∨ level + 1 ≤ k := by
      unfold level at *
      omega
    rcases adjacent with below | above
    · exact (not_lt_of_ge (decreasing.antitone below)) (lt_of_le_of_lt hk.2 left)
    · exact (not_lt_of_ge (decreasing.antitone above)) (lt_of_lt_of_le right hk.1)
  · rintro rfl
    exact center

assert_no_sorry observed_cells
assert_no_sorry horizon_entropy
assert_no_sorry vacuum_amplitude
assert_no_sorry calibrated_level202_amplitude
assert_no_sorry present_clock_rate
assert_no_sorry interval_identifies_level

end OPH.EinsteinBranch.ObservedSphere
