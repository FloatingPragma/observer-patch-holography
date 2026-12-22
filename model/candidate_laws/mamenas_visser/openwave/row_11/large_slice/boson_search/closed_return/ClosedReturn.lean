import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.ClosedReturn

/-- Orient six edges continuously around a cycle. Zero boundary identifies
the values on consecutive edges. A single source-insensitive edge prevents
nonzero circulation when the six edges are the admitted support. -/
theorem mixed_contact_zero_cycle (a b c d e f : ℝ)
    (hab : b - a = 0) (hbc : c - b = 0) (hcd : d - c = 0)
    (hde : e - d = 0) (hef : f - e = 0) (hd : d = 0) :
    a = 0 ∧ b = 0 ∧ c = 0 ∧ d = 0 ∧ e = 0 ∧ f = 0 := by
  refine ⟨?_, ?_, ?_, hd, ?_, ?_⟩ <;> linarith

/-- Orthogonal projection onto zero-boundary readings on an isolated six-edge
cycle. The final four edges have been observed to have zero contrast. The
balance-constrained fit predicts the same nonzero return on all four whenever
the two illuminated observations have nonzero sum. -/
theorem closed_fit_error (a b candidate : ℝ) :
    (a - candidate)^2 + (b - candidate)^2 + 4 * candidate^2 =
    (a - (a + b)/6)^2 + (b - (a + b)/6)^2 + 4 * ((a + b)/6)^2 +
      6 * (candidate - (a + b)/6)^2 := by
  ring

end OPH.MamenasVisser.ClosedReturn
