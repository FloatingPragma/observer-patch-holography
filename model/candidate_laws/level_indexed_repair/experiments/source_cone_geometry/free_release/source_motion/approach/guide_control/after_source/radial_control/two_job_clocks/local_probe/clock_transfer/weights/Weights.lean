import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace OPH.ForkPilotWeights

/-- The four paid comparisons, normalized to one K receipt at O. D is the
price of a Y receipt there. F, B and H price the three incoming doors at Y.
Each Y date can move by e, so each difference has allowance 2e. -/
theorem independent_weight_error (D F B H e : ℝ)
    (a : 12 - 11*F - 8*B < 2*e)
    (b : -140 - 3*D + 140*F + 93*B + H < 2*e)
    (c : -105 - 3*D + 105*F + 93*B + H < 2*e)
    (d : 19 + D - 18*F - 13*B < 2*e) :
    39/86 + (2/43)*H < e := by
  linarith only [a,b,c,d]

/-- The second set of paid comparisons, with equal F and O pilot prices at Y. -/
theorem common_weight_error (D F H e : ℝ)
    (a : -104 - 4*D + 197*F + H < 2*e)
    (b : -105 - 3*D + 198*F + H < 2*e)
    (c : 145 + 4*D - 241*F < 2*e) :
    3489/892 + (245/892)*H < e := by
  linarith only [a,b,c]

assert_no_sorry independent_weight_error
assert_no_sorry common_weight_error
end OPH.ForkPilotWeights
