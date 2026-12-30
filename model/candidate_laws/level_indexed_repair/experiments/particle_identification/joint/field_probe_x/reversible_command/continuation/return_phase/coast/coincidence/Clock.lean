import Mathlib.Tactic

namespace OPH.OpticalReceiptClock

/-- Two dates at N, bracketed by credits at Z in each half of one exposure. -/
theorem unequal_intervals (x y z w : ℝ)
    (hx : 11 < x) (hy : y < 84) (hz : z < 118) (hw : 252 < w) :
    y - x < w - z := by
  linarith

/-- One slow-first book pair suffices, with no rate transfer between runs. -/
theorem single (a r : ℝ) (lo : 163 * a + 11 < 34 * r)
    (hi : 35 * r < 81 * a + 12) : 2951 * a < 23 := by
  linarith

/-- A rate common to both pace orders. -/
theorem clocked (a r : ℝ) (lo : 163 * a + 11 < 34 * r)
    (hi : 38 * r < 89 * a + 13) : 132 * a < 1 := by
  linarith

/-- A rate that also applies with the pilot off. -/
theorem with_control (a r : ℝ) (lo : 163 * a + 11 < 34 * r)
    (hi : 17 * r < 6) : 163 * a < 1 := by
  linarith

end OPH.OpticalReceiptClock
