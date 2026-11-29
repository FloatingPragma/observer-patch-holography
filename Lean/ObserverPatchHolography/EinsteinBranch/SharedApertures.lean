import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.EinsteinBranch.SharedApertures

/-- Regional Shannon entropy on a faithful four-record law (two equal diagonal
and two equal off-diagonal probabilities). The tangent moves mass between the two classes. -/
theorem record_entropy_derivative (a b c : ℝ) (ha : 0<a) (hb : 0<b) :
    HasDerivAt (fun t : ℝ =>
      -2*((a-t*c)*Real.log (a-t*c)+(b+t*c)*Real.log (b+t*c)))
      (2*c*Real.log (a/b)) 0 := by
  have u : HasDerivAt (fun t : ℝ => a-t*c) (-c) 0 := by
    convert (hasDerivAt_const (0:ℝ) a).sub ((hasDerivAt_id (0:ℝ)).mul_const c) using 1
    simp
  have v : HasDerivAt (fun t : ℝ => b+t*c) c 0 := by
    convert (hasDerivAt_const (0:ℝ) b).add ((hasDerivAt_id (0:ℝ)).mul_const c) using 1
    simp
  have hu := u.mul (u.log (by simpa using ha.ne'))
  have hv := v.mul (v.log (by simpa using hb.ne'))
  convert (hu.add hv).const_mul (-2) using 1
  simp only [zero_mul, sub_zero, add_zero]
  rw [Real.log_div ha.ne' hb.ne']
  field_simp
  ring

/-- Arbitrary separately priced one-contact quantities give zero mixed contrast. -/
theorem local_prices_cancel (l₀ l₁ r₀ r₁ : ℝ) :
    (l₀+r₀)-(l₀+r₁)-(l₁+r₀)+(l₁+r₁)=0 := by ring

/-- If the two source ports have fixed fair marginals, the excess among
double successes is the covariance times the independently calibrated sensitivities. -/
theorem two_contact_transfer (c b₁ t₁ b₂ t₂ m : ℝ) :
    c*(b₁*m*b₂-b₁*m*t₂-t₁*m*b₂+t₁*m*t₂) = c*m*(b₁-t₁)*(b₂-t₂) := by ring

/-- W is the mixed difference of the four observed conditional regional areas.
The dense-minus-sparse variation is -c*W for every boundary instrument. -/
theorem area_tangent (c A B C D : ℝ) :
    (-c)*A+c*B+c*C+(-c)*D = -c*(A-B-C+D) := by ring

theorem stationarity_iff (c logOdds W η : ℝ) (hc : 0<c) :
    2*c*logOdds + η*(-c*W)=0 ↔ η*W=2*logOdds := by
  constructor
  · intro h
    have hz : c*(2*logOdds-η*W)=0 := by linarith only [h, show
      c*(2*logOdds-η*W) = 2*c*logOdds+η*(-c*W) by ring]
    linarith [(mul_eq_zero.mp hz).resolve_left hc.ne']
  · intro h
    linear_combination -c*h

/-- Where the measured area is unchanged or increases, the generalized entropy
residual is at least the whole positive source tangent for every positive area price. -/
theorem noncontracting_floor (s c W η : ℝ) (hc : 0≤c) (hw : W≤0) (he : 0≤η) :
    s ≤ s+η*(-c*W) := by
  have hp : 0≤(-c)*W := mul_nonneg_of_nonpos_of_nonpos (neg_nonpos.mpr hc) hw
  exact le_add_of_nonneg_right (mul_nonneg he hp)

assert_no_sorry record_entropy_derivative
assert_no_sorry local_prices_cancel
assert_no_sorry two_contact_transfer
assert_no_sorry area_tangent
assert_no_sorry stationarity_iff
assert_no_sorry noncontracting_floor

#print axioms record_entropy_derivative
#print axioms local_prices_cancel
#print axioms two_contact_transfer
#print axioms area_tangent
#print axioms stationarity_iff
#print axioms noncontracting_floor

end OPH.EinsteinBranch.SharedApertures
