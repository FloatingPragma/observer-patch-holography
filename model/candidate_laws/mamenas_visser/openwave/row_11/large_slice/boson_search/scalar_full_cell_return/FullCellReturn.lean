import Mathlib.Data.Finset.Basic

namespace OPH.MamenasVisser.FullCellReturn

abbrev Link := ℕ × ℕ

/-- The reverse 9–5–1–8 detour with the added 8–3–9–8 loop matches
    the direct 8–9 read but has these five differing link levels. -/
def hiddenReturn : Finset Link :=
  {(1, 5), (1, 8), (3, 8), (3, 9), (5, 9)}

/-- One held return directly through the square with relays 7 and 1. -/
def squareReturn : Finset Link :=
  {(1, 7), (1, 9), (7, 8), (8, 9)}

theorem direct_reader_agrees : (8, 9) ∉ hiddenReturn := by decide

theorem second_reader_separates : (1, 8) ∈ hiddenReturn := by decide

/-- No single fixed link comparison can detect the mismatches in both
    of these calibrated endpoint returns. -/
theorem one_reader_fails (link : Link) :
    ¬ (link ∈ hiddenReturn ∧ link ∈ squareReturn) := by
  have h : Disjoint hiddenReturn squareReturn := by decide
  exact fun hs => Finset.disjoint_left.mp h hs.1 hs.2

end OPH.MamenasVisser.FullCellReturn
