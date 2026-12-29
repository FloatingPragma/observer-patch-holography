import Mathlib.Data.Complex.Basic
import Mathlib.Tactic

namespace OPH.Charge.WeakAdjoint

/-- In the measured eigenbasis of a nonzero traceless Hermitian weak
    component, its two eigenvalues are opposites. Anticommutation sets both
    diagonal entries of the electric command A equal to their negatives. -/
theorem flip_half_turn (a b c d : ℂ) (ha : a = -a) (hd : d = -d)
    (hdet : a*d-b*c = -1) :
    a+d = 0 ∧ a*a+b*c = 1 ∧ a*b+b*d = 0 ∧
    c*a+d*c = 0 ∧ c*b+d*d = 1 := by
  have az : a = 0 := by linear_combination (1/2 : ℂ) * ha
  have dz : d = 0 := by linear_combination (1/2 : ℂ) * hd
  subst a
  subst d
  have bc : b*c = 1 := by linear_combination -hdet
  simp [bc, mul_comm c b]

/-- h is the squared cosine of half the rotation angle. A matched
    one-step pole stays with p ≥ h. A changed pole after two steps
    has probability at most sin²(angle) = 4h(1-h). -/
theorem two_step_bound (h p q : ℝ) (hh : h ≤ p) (hp : p ≤ 1/2)
    (hq : q ≤ 4*h*(1-h)) : q ≤ 4*p*(1-p) := by
  have product : 0 ≤ (p-h)*(1-p-h) :=
    mul_nonneg (by linarith) (by linarith)
  nlinarith

/-- If two measured rates are 0 and 1/2 with common absolute error e,
    the smaller nonnegative root of 4e² - 5e + 1/2 is a lower bound. -/
theorem rate_discrepancy (p q e : ℝ) (hp : p ≤ e) (he : e ≤ 1/2)
    (hq : 1/2-e ≤ q) (hcurve : q ≤ 4*p*(1-p)) :
    0 ≤ -(4*e^2-5*e+1/2) := by
  have h := two_step_bound p e q hp he hcurve
  nlinarith

end OPH.Charge.WeakAdjoint
