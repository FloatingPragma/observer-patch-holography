import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Finite algebra for one SO(2)-invariant residual. Existence of a matched
tetrad, the regional measurements and the acceleration law are hypotheses.
-/
namespace ReciprocalSeam.Directions

/-- Rest and opposite obliques cancel the time-radial term. -/
theorem scalar_bound (a f c d e : ℝ) (h : |a| ≤ e)
    (p : |4*a + 4*f + c + 2*d| ≤ e) (m : |4*a - 4*f + c + 2*d| ≤ e) :
    |(a+c+2*d)/2| ≤ 2*e := by
  rw [abs_le] at *
  constructor <;> linarith

/-- Two timelike probes cannot decode that scalar with unrestricted radial flux.
The sum of weights follows by evaluating the metric. The other hypotheses
are the coefficients of time, radial and mixed entries of the tensor. -/
theorem two_impossible (x y t u r s : ℝ) (sum : x+y = -1)
    (time : x*t^2 + y*u^2 = 1/2) (rad : x*r^2 + y*s^2 = 1/2)
    (mixed : x*t*r + y*u*s = 0) : False := by
  have h : x*y*(t*s-u*r)^2 = 1/4 := by
    calc
      _ = (x*t^2 + y*u^2)*(x*r^2 + y*s^2) - (x*t*r + y*u*s)^2 := by ring
      _ = _ := by rw [time, rad, mixed]; ring
  have pos : 0 < x*y := by
    by_contra! hx
    linarith [mul_nonpos_of_nonpos_of_nonneg hx (sq_nonneg (t*s-u*r))]
  have hx : x ≤ 0 := by nlinarith [congrArg (fun z => x*z) sum, sq_nonneg x]
  have hy : y ≤ 0 := by nlinarith [congrArg (fun z => y*z) sum, sq_nonneg y]
  linarith [mul_nonpos_of_nonpos_of_nonneg hx (sq_nonneg t),
    mul_nonpos_of_nonpos_of_nonneg hy (sq_nonneg u)]

/-- Four probes interpolate a contraction, with t the squared spatial norm,
z the radial coordinate divided by sqrt(3), and b = sqrt(3) X_{0r}. -/
theorem held (a b c d t z g : ℝ) :
    (1+t)*a + 2*g*z*b + 3*z^2*c + (t-3*z^2)*d =
    (1-t/3)*a + (z^2/2+g*z/4)*(4*a+4*b+3*c) +
    (z^2/2-g*z/4)*(4*a-4*b+3*c) + (t/3-z^2)*(4*a+3*d) := by ring

theorem gain (t z g : ℝ) (h : 3*z^2 ≤ t) (cap : t ≤ 3)
    (gp : 0 ≤ g) (gc : g ≤ 2) :
    |1-t/3| + |z^2/2+g*z/4| + |z^2/2-g*z/4| + |t/3-z^2| ≤ 5/4 := by
  rw [abs_of_nonneg (show 0 ≤ 1-t/3 by linarith),
    abs_of_nonneg (show 0 ≤ t/3-z^2 by linarith)]
  have h1 : g^2 ≤ 4 := by nlinarith
  have h2 := sq_nonneg (4*z-g)
  have h3 := sq_nonneg (4*z+g)
  rcases le_total 0 (z^2/2+g*z/4) with a|a <;>
    rcases le_total 0 (z^2/2-g*z/4) with b|b <;>
    first | rw [abs_of_nonneg a, abs_of_nonneg b]; linarith [sq_nonneg z]
          | rw [abs_of_nonneg a, abs_of_nonpos b]; linarith
          | rw [abs_of_nonpos a, abs_of_nonneg b]; linarith
          | rw [abs_of_nonpos a, abs_of_nonpos b]; linarith [sq_nonneg z]

end ReciprocalSeam.Directions
