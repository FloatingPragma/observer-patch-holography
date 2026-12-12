import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! Recoil and unconditioned acceleration of the four-position release. -/

namespace OPH.ReciprocalSeam.VacuumRelease

/-- Each distinct ordered two-hop history contributes its intermediate
    coordinate relative to the mean endpoints. At each occupied owner
    the three outgoing coordinates average to that owner's coordinate.
    a and b are the two surviving field overlaps times the preparation
    coherence. The reverse orientations have already been added. -/
theorem four_position (d u a b : ℝ) :
    -(a*((u-2*d/3)+(u+d/3)-2*(u-d/3)) +
      b*((u-d/3)+(u+2*d/3)-2*(u+d/3)))/8 =
    -d*(a-b)/24 := by ring

theorem mobile {d a b c : ℝ} (hd : 0 < d)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    0 < d^2*(a+4*b+c)/36 := by positivity

/-- Two preparations have equal one-hop correlations. They give the
    same work for every applied phase difference on every bond. -/
theorem first_moment (x y z : ℝ) :
    (2*(x+y+z)+(-x-y-z))/3 =
    ((-x+y+z)+(x-y+z)+(x+y-z))/3 ∧
    ((-x+y+z)+(x-y+z)+(x+y-z))/3 = (x+y+z)/3 := by
  constructor <;> ring

/-- The two-step response reverses sign. -/
theorem second_moment (a b : ℝ) :
    ((-a-b)+(-a+b)+(a+b))/3 = -(a-b)/3 := by ring

/-- Neutral collections of load-one substitutions have a common
    inertially weighted initial acceleration when the component
    responses are equal across their respective launch regions. -/
theorem neutral_cloud {m n N u v : ℝ} (hm : 0 < m) (hn : 0 < n) (hN : 0 < N) :
    (3*N*m*u + N*n*v)/(3*N*m + N*n) = (3*m*u + n*v)/(3*m+n) := by
  rw [show 3*N*m*u + N*n*v = N*(3*m*u+n*v) by ring]
  rw [show 3*N*m + N*n = N*(3*m+n) by ring]
  have h : 0 < 3*m+n := by positivity
  field_simp

/-- Adding an insensitive but mobile neutral component dilutes that
    acceleration. -/
theorem dilution {a m r : ℝ} (ha : 0 < a) (hm : 0 < m) (hr : 0 < r) :
    a/(m+r) < a/m := by
  exact div_lt_div_of_pos_left ha hm (lt_add_of_pos_right _ hr)

assert_no_sorry four_position
assert_no_sorry mobile
assert_no_sorry first_moment
assert_no_sorry second_moment
assert_no_sorry neutral_cloud
assert_no_sorry dilution

end OPH.ReciprocalSeam.VacuumRelease
