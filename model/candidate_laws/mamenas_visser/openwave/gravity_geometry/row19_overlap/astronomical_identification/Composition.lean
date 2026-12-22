import Mathlib.Tactic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Util.AssertNoSorry

namespace MV.CollarComposition

/-- Product word probabilities give additive modular scores. -/
theorem product_score (p q : ℝ) (hp : p ≠ 0) (hq : q ≠ 0) :
    -Real.log (p*q) = -Real.log p + -Real.log q := by
  rw [Real.log_mul hp hq]; ring

/-- Independent products have zero covariance of the signed action. -/
theorem variance_composition (m n s t : ℝ) :
    (s + 2*(m*n) + t) - (m+n)^2 = (s-m^2)+(t-n^2) := by ring

/-- Every nonzero signed change of a product Gibbs collar contradicts
quadrature if a single universal linear calibration makes it the amplitude. -/
theorem two_mean_scores_fail_quadrature {a : ℝ} (ha : a ≠ 0) :
    (a+a)^2 ≠ a^2+a^2 := by
  have : 0 < a^2 := sq_pos_of_ne_zero ha
  nlinarith

/-- On a middle/middle coincidence, booking gives the same zero signed
action as holding. Every test of the action alone has the same expectation
for any conditional negative-sign probability on that pair. -/
theorem middle_action_invariant (p w : ℝ) (test : ℤ → ℝ) :
    (p*w)*test 0 + (p*(1-w))*test 0 = p*test 0 := by ring

/-- Every symmetric report on the complete records of two shells has the
same distribution when the preparations on those shells exchange places.
Indicator tests give the corresponding probability of each report. -/
theorem symmetric_report_swap {ι : Type*} [Fintype ι] (p q : ι → ℝ)
    (report : ι → ι → ℝ) (hs : ∀ a b, report a b = report b a) :
    (∑ a, ∑ b, p a * q b * report a b) = ∑ a, ∑ b, q a * p b * report a b := by
  calc
    _ = ∑ b, ∑ a, p a * q b * report a b := Finset.sum_comm
    _ = _ := by
      apply Finset.sum_congr rfl
      intro b _
      apply Finset.sum_congr rfl
      intro a _
      rw [hs a b]
      ring

/-- Two cold spherical shells may carry the same total while their inner
force records differ at the same ordinary coupling and radius. -/
theorem shell_swap {m G r : ℝ} (hm : 0 < m) (hG : 0 < G) (hr : 0 < r) :
    m + 0 = 0 + m ∧ G*m/r^2 > G*0/r^2 := by
  constructor
  · ring
  · simpa using div_pos (mul_pos hG hm) (sq_pos_of_pos hr)

/-- Paired proper-frame readings at speeds ±3/5, with c=1.
The coefficient of the flux changes sign and cancels. -/
noncomputable def boosted (rho flux pressure sign : ℝ) : ℝ :=
  (25*rho+30*sign*flux+9*pressure)/16

theorem active_from_six (rho qx qy qz px py pz : ℝ) :
    (8*(boosted rho qx px 1 + boosted rho qx px (-1) +
        boosted rho qy py 1 + boosted rho qy py (-1) +
        boosted rho qz pz 1 + boosted rho qz pz (-1))-66*rho)/9 =
    rho+px+py+pz := by unfold boosted; ring

/-- Even a positive rest-frame density cannot fix the sign of the active
trace without a pressure premise. Both isotropic witnesses obey |p| ≤ rho. -/
theorem rest_reading_allows_both_signs {rho : ℝ} (h : 0 < rho) :
    |-(2/3)*rho| ≤ rho ∧ rho+3*0 > 0 ∧ rho+3*(-(2/3)*rho)<0 := by
  rw [abs_of_nonpos (by linarith : -(2/3)*rho ≤ 0)]
  constructor <;> [linarith; constructor <;> linarith]

assert_no_sorry product_score
assert_no_sorry variance_composition
assert_no_sorry two_mean_scores_fail_quadrature
assert_no_sorry middle_action_invariant
assert_no_sorry symmetric_report_swap
assert_no_sorry shell_swap
assert_no_sorry active_from_six
assert_no_sorry rest_reading_allows_both_signs

end MV.CollarComposition
