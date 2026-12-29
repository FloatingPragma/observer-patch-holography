import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace OPH.OpticalClockTransfer

/-- The short reference arrives before the science inlet. Both the outward
and returning causal paths can include positive holding times. -/
theorem transit_bracket (emit first science priorReply close range : ℝ)
    (outward : range ≤ first - emit) (returnLeg : range ≤ close - priorReply) :
    range + (science - first) ≤ science - emit ∧
      science - emit ≤ (close - emit) - (priorReply - science) - range := by
  constructor <;> linarith

theorem range_budget (a b p q range : ℝ) (firstLeg : range ≤ p - a)
    (lastLeg : range ≤ b - q) : 2 * range + (q - p) ≤ b - a := by
  linarith

/-- Direct R4–5 encloses two J intervals. Reflected J1–2 encloses three R
intervals. The R and J periods here are the means on these measured cuts. -/
theorem transfer_factor (jD rD jF rF : ℝ) (pos : 0 < rF) (nonnegative : 0 ≤ jD)
    (direct : 2 * jD ≤ rD) (reflected : 3 * rF ≤ jF) :
    6 * jD * rF ≤ jF * rD := by
  have a := mul_nonneg (sub_nonneg.mpr direct) (show 0 ≤ jF by linarith)
  have b := mul_nonneg (sub_nonneg.mpr reflected) nonnegative
  nlinarith

assert_no_sorry transit_bracket
assert_no_sorry range_budget
assert_no_sorry transfer_factor

end OPH.OpticalClockTransfer
