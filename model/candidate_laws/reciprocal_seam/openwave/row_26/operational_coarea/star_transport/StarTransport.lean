import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry
import Mathlib.Data.Real.Basic

/-! Bounds used for the commissioned honeycomb material release.
The hop counts, electric sectors and energetic decompositions are supplied
by the combinatorial argument and the separate executable checks. -/

namespace OPH.StarTransport

set_option autoImplicit false

/-- Inserting one copy of (1 + λE − λH) on both sides advances a first
nonzero moment by two places. -/
theorem first_moment (x y z c lam : ℝ) (hx : x = 0) (hy : y = 0)
    (hz : z ≠ 0) (hlam : lam ≠ 0) :
    c^2 * x - 2*c*lam*y + lam^2 * z ≠ 0 := by
  simpa [hx, hy] using mul_ne_zero (pow_ne_zero 2 hlam) hz

/-- Upper bound on leakage during free evolution of a bare angular star.
The first hypothesis is the disconnected energy gap times its amplitude. -/
theorem bare_connected (q r b : ℝ) (hq : 0 ≤ q)
    (h : (89/9)*q ≤ r + b) (hr : r^2 ≤ 3/2) (hb : b^2 ≤ 3) :
    91/100 < 1-q^2 := by
  have h1 : r < 49/40 := by nlinarith [sq_nonneg (r - 49/40)]
  have h2 : b < 1733/1000 := by nlinarith [sq_nonneg (b - 1733/1000)]
  have h3 : q < 3/10 := by linarith
  nlinarith [mul_pos (sub_pos.mpr h3) (show 0 < 3/10+q by linarith)]

/-- Measured variance of the lower two-dimensional Ritz preparation. -/
theorem ritz_residual (lam r : ℝ) (hlam : 0 < lam)
    (heq : (3/2)*lam^2 + (442/27)*lam = 1)
    (hr : r^2 * (1+(3/2)*lam^2) = (2210/729)*(3/2)*lam^2) :
    r < 14/100 := by
  have h : lam < 61/1000 := by nlinarith [sq_nonneg (lam - 61/1000)]
  have hsq : lam^2 < (61/1000:ℝ)^2 := by
    nlinarith [mul_pos (sub_pos.mpr h) (show 0 < 61/1000 + lam by linarith)]
  nlinarith [sq_nonneg (r - 14/100), sq_nonneg (r*lam)]

theorem dressed_connected (q r b : ℝ) (hq : 0 ≤ q)
    (h : (89/9)*q ≤ r + b) (hr : r < 14/100) (hb : b^2 ≤ 3) :
    96/100 < 1-q^2 := by
  have h2 : b < 1733/1000 := by nlinarith [sq_nonneg (b - 1733/1000)]
  have h3 : q < 1/5 := by linarith
  nlinarith [mul_pos (sub_pos.mpr h3) (show 0 < 1/5+q by linarith)]

/-- The centre and three equal leaves admit a scalar trial vector (1,1/4,1/4,1/4). -/
theorem canonical_trial :
    (5/3:ℝ) + 3*(28/9)*(1/4)^2 - 3*(1/4) < (127/100)*(1+3*(1/4)^2) := by
  norm_num

/-- Bound for the endpoint and interior norms of the connected path. -/
theorem path_energy (x y : ℝ) :
    (153/100)*(x^2+y^2) ≤ (17/6)*x^2 + (31/18)*y^2 - x*y := by
  nlinarith [sq_nonneg ((391/150)*x-y), sq_nonneg y]

/-- Bound for the centre and the three-leaf norm in a nonzero circulation sector. -/
theorem loop_energy (x y w : ℝ) (hw : w^2 = 3) :
    (143/100)*(x^2+y^2) ≤ 2*x^2 + (25/9)*y^2 - w*x*y := by
  nlinarith [sq_nonneg ((57/50)*x-w*y), congrArg (fun t : ℝ => t*y^2) hw, sq_nonneg y]

/-- A unit vector orthogonal to the canonical ground line at every star
has energy above the cutoff. s and p are connected star and path norms,
q is the disconnected norm and z bounds the off-block action. -/
theorem bulk_gap (s p q z energy : ℝ) (unit : s^2+p^2+q^2 = 1)
    (bound : z^2 ≤ (3/2)*s^2 + 3*p^2)
    (estimate : (5243/100)*s^2 + (5253/100)*p^2 + 64*q^2 - 2*q*z ≤ energy) :
    5227/100 < energy := by
  by_cases h : s^2+p^2 = 0
  · have hz : z = 0 := by nlinarith [sq_nonneg s, sq_nonneg p]
    rw [hz] at estimate
    nlinarith [sq_nonneg s, sq_nonneg p]
  · have hp : 0 < s^2+p^2 := lt_of_le_of_ne (add_nonneg (sq_nonneg s) (sq_nonneg p)) (Ne.symm h)
    nlinarith [sq_nonneg ((1173/100)*q-z), sq_nonneg s, sq_nonneg p]

/-- Threefold invariance of a projected planar vector kills both components. -/
theorem fixed_vector (x y w : ℝ) (hw : w^2 = 3)
    (h1 : 2*x = -x-w*y) (h2 : 2*y = w*x-y) : x = 0 ∧ y = 0 := by
  have h3 : w^2*x = 3*x := by rw [hw]
  have h4 : w^2*y = 3*y := by rw [hw]
  constructor
  · nlinarith [congrArg (fun t : ℝ => w*t) h2]
  · nlinarith [congrArg (fun t : ℝ => w*t) h1]

/-- For any selected line the summed squared overlaps with three orthonormal
images are at most one. Equal occupation gives at most one third. -/
theorem mixed_selection (a b c : ℝ) (h : a+b+c ≤ 1) :
    (a+b+c)/3 ≤ 1/3 := by linarith

end OPH.StarTransport

assert_no_sorry OPH.StarTransport.first_moment
assert_no_sorry OPH.StarTransport.bare_connected
assert_no_sorry OPH.StarTransport.ritz_residual
assert_no_sorry OPH.StarTransport.dressed_connected
assert_no_sorry OPH.StarTransport.canonical_trial
assert_no_sorry OPH.StarTransport.path_energy
assert_no_sorry OPH.StarTransport.loop_energy
assert_no_sorry OPH.StarTransport.bulk_gap
assert_no_sorry OPH.StarTransport.fixed_vector
assert_no_sorry OPH.StarTransport.mixed_selection
