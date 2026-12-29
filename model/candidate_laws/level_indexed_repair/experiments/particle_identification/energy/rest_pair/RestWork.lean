import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace RestWork

/-- Project a paid record to working inventory, external admissions and
    collection losses. A matched issue and receipt is one internal step. -/
inductive Ledger (start : ℕ) : ℕ → ℕ → ℕ → Prop
  | opening : Ledger start start 0 0
  | fund {n a d} : Ledger start n a d → Ledger start (n + 1) (a + 1) d
  | internal {n a d} : Ledger start n a d → Ledger start n a d
  | collect {n a d} : Ledger start (n + 1) a d → Ledger start n a (d + 1)

theorem balance {s n a d : ℕ} (record : Ledger s n a d) : s + a = n + d := by
  induction record with
  | opening => rfl
  | fund _ ih | internal _ ih | collect _ ih => omega

/-- Once witnessed at a given terminal with no loss, the measured cost is
    minimal over *all* routes to that terminal, including lossy ones. -/
theorem minimum_cost {s n a b d : ℕ}
    (witness : Ledger s n a 0) (alternative : Ledger s n b d) :
    b = a + d := by
  have := balance witness
  have := balance alternative
  omega

/-- The observed input vectors use the same fixed probes, clock and two
    meter strokes. The remaining strokes, if any, are at the vacant sites.
    No composition law is assumed for the four initial values. -/
theorem common_terminal {blank left right pair fixed gA gB target : ℝ}
    (t0 : blank + fixed + gA + gB = target)
    (tA : left + fixed + gB = target)
    (tB : right + fixed + gA = target)
    (tAB : pair + fixed = target) :
    left - blank = gA ∧ right - blank = gB ∧
    pair - blank = (left - blank) + (right - blank) := by
  constructor
  · linarith
  constructor <;> linarith

theorem held_readings {blank left right pair gA gB : ℝ}
    (work : left - blank = gA ∧ right - blank = gB ∧
        pair - blank = (left - blank) + (right - blank))
    (uniform : gA = gB) (anchor : left - blank = 511) :
    right - blank = 511 ∧ pair - blank = 1022 := by
  obtain ⟨_, _, _⟩ := work
  constructor <;> linarith

end RestWork
