import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite algebra of the central and displaced diamond readings. The local
volume expansion and the shared marker model are hypotheses. P and Q here
are the quadratic parts. Include any remainders in the reading errors. -/
namespace ReciprocalSeam.FiveCentres

/-- The two Hessian terms cancel independently. -/
theorem cancel {m c h l a b Htt S P Q : ℝ}
    (ha : a^2 = (1-l^2)/15) (hb : b^2 = (1-l^2)/8)
    (centre : P = m + h^2 * (m*c + Htt/120 + S/60))
    (shifted : Q = m + l^2*h^2 * (m*c + Htt/120 + S/60)
      + h^2 * (a^2*Htt/8 + 2*b^2*S/15)) :
    P - Q = (1-l^2)*h^2*m*c := by
  rw [centre, shifted, ha, hb]
  ring

/-- Errors on the two normalized readings and an independent estimate d of
the central marker density m. No statistical independence is required. -/
theorem stability {P Q p q m d c k εP εQ εm : ℝ}
    (hk : 0 < k) (hd : 0 < d) (contrast : P - Q = k*m*c)
    (hp : |p-P| ≤ εP) (hq : |q-Q| ≤ εQ) (hm : |d-m| ≤ εm) :
    |(p-q)/(k*d) - c| ≤ (εP + εQ + |c| * k * εm)/(k*d) := by
  have pos := mul_pos hk hd
  have error : (p-q)/(k*d) - c = ((p-P) - (q-Q) + c*k*(m-d))/(k*d) := by
    apply (eq_div_iff pos.ne').mpr
    rw [sub_mul, div_mul_cancel₀ _ pos.ne']
    linear_combination contrast
  rw [error, abs_div, abs_of_pos pos]
  apply div_le_div_of_nonneg_right _ pos.le
  refine (abs_add_le _ _).trans (add_le_add ((abs_sub _ _).trans (add_le_add hp hq)) ?_)
  rw [abs_mul, abs_mul, abs_of_pos hk, abs_sub_comm m d]
  exact mul_le_mul_of_nonneg_left hm (mul_nonneg (abs_nonneg _) hk.le)

assert_no_sorry cancel
assert_no_sorry stability

end ReciprocalSeam.FiveCentres
