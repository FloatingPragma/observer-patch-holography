import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! One outward ray with fixed nonzero launch sine s in a stationary
spherical band. The local angle, ray equation, integrated moments and
geodesic relation are hypotheses. These are finite identities only. -/
namespace ReciprocalSeam.AngularRelease

/-- α and c are the sine and cosine of the local incidence angle, b is
the derivative of the measured azimuth with respect to area radius x,
and f is √F. No expansion in the launch sine is used. -/
theorem density (x u s N Nu f α c b : ℝ)
    (lapse : 0 < Nu) (radial : 0 < f)
    (angle : x * Nu * α = u * s * N)
    (ray : x * f * c * b = α) :
    x^3 * c * b = u*s*x*N / (Nu*f) := by
  rw [eq_div_iff (mul_pos lapse radial).ne']
  linear_combination x*angle + x^2*Nu*ray

/-- I is the integral of x N/√F. C is the count rate weighted by u/x
and A contains the angular factor and marker density. Fixed gains cancel. -/
theorem common_rate (u s A I Nu H C : ℝ)
    (lapse : 0 < Nu) (angular : Nu*H = u*s*I) (markers : Nu*C = A*u*I) :
    s*C = A*H := by
  apply mul_left_cancel₀ lapse.ne'
  linear_combination s*markers - A*angular

/-- On the de Sitter blank N=√F and Nu=q. The finite angular reading
uses H=∫ x³ cos(θ) dΦ. Its log variation is k. -/
theorem normalize (u v s q H dH k : ℝ)
    (aperture : 0 < u) (launch : 0 < s)
    (blank : 2*q*H = u*s*(v^2-u^2)) (slope : dH = H*k) :
    (v^2-u^2)*k = (2*q/(u*s))*dH := by
  rw [div_mul_eq_mul_div, eq_div_iff (mul_pos aperture launch).ne']
  linear_combination -k*blank - 2*q*slope

/-- mn and mp integrate x times δlog N and x times δlog √F. The output
is the inward change −∫ δa dx with respect to areal radius. -/
theorem release (u v s q H dH z k nu nv mn mp inward : ℝ)
    (aperture : 0 < u) (launch : 0 < s)
    (blank : 2*q*H = u*s*(v^2-u^2)) (slope : dH = H*k)
    (clock : z = nv-nu)
    (moment : (v^2-u^2)*(k+nu) = 2*(mn-mp))
    (geodesic : inward = (1-v^2)*nv - (1-u^2)*nu + 2*mn - 2*mp) :
    (1-v^2)*z + (2*q/(u*s))*dH = inward := by
  rw [← normalize u v s q H dH k aperture launch blank slope]
  linear_combination (1-v^2)*clock + moment - geodesic

/-- At fixed calibrated radii and launch sine, propagate absolute errors
in spacing and angular slope to the inferred integral. -/
theorem precision (u v s q dz dH ez eH : ℝ)
    (aperture : 0 < u) (launch : 0 < s) (lapse : 0 < q)
    (inside : v^2 ≤ 1) (spacing : |dz| ≤ ez) (shape : |dH| ≤ eH) :
    |(1-v^2)*dz + (2*q/(u*s))*dH| ≤ (1-v^2)*ez + (2*q/(u*s))*eH := by
  have a : 0 ≤ 1-v^2 := sub_nonneg.mpr inside
  have b : 0 ≤ 2*q/(u*s) :=
    div_nonneg (mul_nonneg (by norm_num) lapse.le) (mul_pos aperture launch).le
  apply le_trans (abs_add_le _ _)
  rw [abs_mul, abs_mul, abs_of_nonneg a, abs_of_nonneg b]
  exact add_le_add (mul_le_mul_of_nonneg_left spacing a)
    (mul_le_mul_of_nonneg_left shape b)

assert_no_sorry density
assert_no_sorry common_rate
assert_no_sorry normalize
assert_no_sorry release
assert_no_sorry precision

end ReciprocalSeam.AngularRelease
