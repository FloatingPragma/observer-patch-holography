import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Data.Real.Basic

/-! The bilateral words that give these terms are checked in paired.py.
    The phase detector below is conditional on an independent calibration. -/

namespace OPH.Return

/-- x and y include the two other receipts and all three issues at A and B.
    ut, vt, wt denote the payments on the common tails. -/
theorem cancellation {G : Type*} [AddCommGroup G]
    (s x y au ua bv vb dw du ud dv vd ut vt wt : G) :
    (s + x) + (s + y) - (-s - dw + ud - dv + vd - du)
      - (au - ud + du - ua) - (bv - vd + dv - vb)
      - (x + ua) - (y + vb)
      + ((au - ut) - (-ut)) + ((bv - vt) - (-vt)) - ((dw - wt) - (-wt))
      = s + s + s := by abel

noncomputable def bright (a : ℝ) := (1 + a) / 2

/-- If two unit relative phases have product close to minus one, their
    bright fractions sum to nearly one. No phase branch needs unwrapping. -/
theorem resolution (a b c d : ℝ)
    (left : a^2 + b^2 = 1) (right : c^2 + d^2 = 1) :
    (bright a + bright c - 1)^2 ≤ bright (a*c - b*d) := by
  unfold bright
  nlinarith [sq_nonneg (b-d)]

theorem complement (a b c d : ℝ)
    (left : a^2 + b^2 = 1) (right : c^2 + d^2 = 1)
    (opposite : a*c - b*d = -1) :
    bright a + bright c = 1 := by
  have h := resolution a b c d left right
  rw [opposite] at h
  have h0 : bright (-1) = 0 := by unfold bright; norm_num
  rw [h0] at h
  nlinarith [sq_nonneg (bright a + bright c - 1)]

end OPH.Return
