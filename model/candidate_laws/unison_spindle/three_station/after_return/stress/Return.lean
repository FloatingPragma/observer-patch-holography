import Mathlib.Data.Real.Basic
import Mathlib.Util.AssertNoSorry
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Finite implications after identifying the meter, events and source.
The detector distribution, Maxwell equations on an open set, geometry
and balance of null contractions are external to these identities. -/

namespace Spindle.AfterReturn

/-- A constant duality rotation preserves a fixed nonzero electric flux
and zero magnetic flux only if it is the identity. -/
theorem lock (c s q : ℝ) (hne : q ≠ 0) (e : c*q=q) (b : s*q=0) :
    c=1 ∧ s=0 := by
  constructor
  · exact mul_right_cancel₀ hne (by simpa using e : c*q=1*q)
  · exact (mul_eq_zero.mp b).resolve_right hne

/-- A measured difference in the direction chosen by calibration yields
a lower bound on the projected mismatch. -/
theorem projected (d noise obs limit : ℝ)
    (decomp : obs = d + noise) (control : noise ≤ limit) :
    obs - limit ≤ d := by linarith

/-- Polarization converts two powers to a determinant. -/
theorem contrast (a b c d : ℝ) :
    (a+d)^2 + (b-c)^2 - ((a-d)^2+(b+c)^2) = 4*(a*d-b*c) := by
  ring

/-- Compress three equal row sums by subtracting the third row.
Here a,b,c and d,e,f are the two triples of differences, which have sum zero. -/
theorem volume (a b c d e f x y z : ℝ) (p : a+b+c=0) (r : d+e+f=0) :
    a*(e*z-f*y)-b*(d*z-f*x)+c*(d*y-e*x) = (x+y+z)*(a*e-b*d) := by
  rw [show c = -a-b by linarith, show f = -d-e by linarith]
  ring

/-- For a rank witness, the smallest singular value controls volume
relative to total squared power. -/
theorem singular (a b c : ℝ) (hc : 0 ≤ c) :
    2*(a*b*c) ≤ c*(a^2+b^2+c^2) := by
  linarith only [mul_nonneg hc (sq_nonneg (a-b)), mul_nonneg hc (sq_nonneg c)]

/-- Opposite rays remove the momentum terms. For a trace-free tensor,
the indicated combination isolates the longitudinal field energy. -/
theorem rays (r x y z p q w : ℝ) (tr : x+y+z=r) :
    (r+2*p+x)+(r-2*p+x)+(r+2*q+y)+(r-2*q+y)-
      (r+2*w+z)-(r-2*w+z) = 4*(r-z) := by
  linarith

/-- R bounds the magnitude of the six changes in null Ricci.
s is the lower bound on the third singular value, g the gain bound,
e the change in T00 minus Tnn and k the common coupling. -/
theorem response (s g e R k : ℝ) (hk : 0 < k)
    (field : s^2 ≤ 2*g^2*e) (nulls : 4*k*e ≤ 6*R) :
    k*s^2 ≤ 3*g^2*R := by
  linarith only [mul_le_mul_of_nonneg_left field hk.le,
    mul_le_mul_of_nonneg_left nulls (sq_nonneg g)]

assert_no_sorry lock
assert_no_sorry contrast
assert_no_sorry volume
assert_no_sorry singular
assert_no_sorry rays
assert_no_sorry response
#print axioms response
end Spindle.AfterReturn
