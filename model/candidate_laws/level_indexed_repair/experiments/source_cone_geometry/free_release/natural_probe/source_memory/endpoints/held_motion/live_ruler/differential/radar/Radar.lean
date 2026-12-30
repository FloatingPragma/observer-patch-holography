import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.RadarCuts

/-- Three signed visits A,B,A. Positive local durations suffice for the
    second divided difference to have the sign of A-B. -/
theorem outward_then_return {a b u v : ℝ} (hab : a < b) (hu : 0 < u) (hv : 0 < v) :
    2 * ((a-b)/u + (a-b)/v) / (u+v) < 0 := by
  have hn : a-b < 0 := sub_neg.mpr hab
  exact div_neg_of_neg_of_pos
    (mul_neg_of_pos_of_neg (by norm_num)
      (add_neg (div_neg_of_neg_of_pos hn hu) (div_neg_of_neg_of_pos hn hv)))
    (add_pos hu hv)

/-- The blank 7/4 vs occupied 7/7 contrast survives independently
    subtracting the entire addressed responder's delay in each exposure. -/
theorem reflector_delays {b₀ b₁ f₀ f₁ : ℝ}
    (hb₀ : b₀ < 1) (hb₁ : 0 ≤ b₁) (hf₀ : 0 ≤ f₀) (hf₁ : f₁ < 1) :
    1 < ((7-b₀) - (4-b₁)) - ((7-f₀) - (7-f₁)) := by
  linarith

/-- On the live exposure the turn-minus-launch difference is greater than
    two caller ticks vacant and strictly negative for either occupied arm. -/
theorem live_order {b₀ b₁ f₀ f₁ : ℝ}
    (hb₁ : b₁ < 1) (hb₀ : 0 ≤ b₀) (hf₀ : f₀ < 1) (hf₁ : 0 ≤ f₁) :
    2 < (5-b₁) - (2-b₀) ∧ (1-f₁) - (2-f₀) < 0 := by
  constructor <;> linarith

/-- A later return keeps its order after deducting any wait strictly
    shorter than its own last tick, for arbitrary increasing tick dates. -/
theorem arbitrary_redating {earlier finalPrevious later earlyWait lateWait : ℝ}
    (h : earlier ≤ finalPrevious) (hw : 0 ≤ earlyWait)
    (hgap : lateWait < later-finalPrevious) :
    earlier-earlyWait < later-lateWait := by
  linarith

assert_no_sorry arbitrary_redating
assert_no_sorry live_order
assert_no_sorry outward_then_return
assert_no_sorry reflector_delays

end OPH.RadarCuts
