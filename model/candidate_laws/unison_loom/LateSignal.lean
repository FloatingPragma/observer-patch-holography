import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite comparisons for late information. Metric calibration,
source identity, and the statistical attribution are separate inputs. -/
namespace Loom.LateSignal

-- The two visits compensate even when intervening gains are nonzero.
theorem compensate (a b offset : ℝ) :
    (a + offset) + (b - offset) = a + b := by ring

-- For a possible source direction in a spherical triangle, a unit
-- normal perpendicular to the target has dot products h1,h2,h3.
-- L is the norm of the positive linear combination before normalizing.
theorem triangle {a b c L h1 h2 h3 k : ℝ}
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hk : 0 ≤ k)
    (hL : 0 < L) (bound : L ≤ a+b+c)
    (p : k ≤ h1) (q : k ≤ h2) (r : k ≤ h3) :
    k ≤ (a*h1+b*h2+c*h3)/L := by
  apply (le_div_iff₀ hL).mpr
  nlinarith [mul_le_mul_of_nonneg_left bound hk, mul_le_mul_of_nonneg_left p ha,
    mul_le_mul_of_nonneg_left q hb, mul_le_mul_of_nonneg_left r hc]

-- Squared Euclidean distance in the initial comoving slice.
-- The sine bound is only needed at positive cosine.
theorem separate {r s k u : ℝ} (hr : 0 ≤ r) (hs : 0 ≤ s)
    (hk : k^2 ≤ 1) (angle : u ≤ 0 ∨ u^2+k^2 ≤ 1) :
    (k*r)^2 ≤ r^2+s^2-2*r*s*u ∧ (k*s)^2 ≤ r^2+s^2-2*r*s*u := by
  rcases angle with h | h
  · have neg := mul_nonpos_of_nonneg_of_nonpos (mul_nonneg hr hs) h
    constructor
    · nlinarith [mul_le_mul_of_nonneg_right hk (sq_nonneg r), sq_nonneg s]
    · nlinarith [mul_le_mul_of_nonneg_right hk (sq_nonneg s), sq_nonneg r]
  · constructor
    · nlinarith [sq_nonneg (s-r*u), mul_le_mul_of_nonneg_right h (sq_nonneg r)]
    · nlinarith [sq_nonneg (r-s*u), mul_le_mul_of_nonneg_right h (sq_nonneg s)]

-- d is initial separation in horizon units, m and n are the
-- remaining conformal intervals at emission and reception.
theorem small {k r d m n : ℝ} (hk : 0 < k) (hd : 0 ≤ d) (hn : 0 < n)
    (angle : (k*r)^2 ≤ d^2) (cause : d ≤ m-n) :
    r < m/k := by
  apply (lt_div_iff₀ hk).mpr
  by_contra! h
  nlinarith [mul_pos hn (show 0 < k*r+d by linarith)]

-- Radii are evaluated at emission and measured in horizon units.
-- d is the initial physical separation, u is the cosine of the angle,
-- and c is a certified lower bound for the chord on the unit sphere.
theorem outer_chord {r s b c u d : ℝ} (hb : 0 ≤ b) (hr : b ≤ r) (hs : b ≤ s)
    (angle : c^2 ≤ 2-2*u) (distance : d^2 = r^2+s^2-2*r*s*u) :
    (b*c)^2 ≤ d^2 := by
  have hrs : b*b ≤ r*s := mul_le_mul hr hs hb (le_trans hb hr)
  have h₁ := mul_le_mul_of_nonneg_right hrs (sq_nonneg c)
  have h₂ := mul_le_mul_of_nonneg_left angle
    (mul_nonneg (le_trans hb hr) (le_trans hb hs))
  nlinarith [sq_nonneg (r-s)]

-- A finite reply leaves a positive fraction n of the null budget unused.
-- No relation between event indices and that fraction is necessary.
theorem outer_unreachable {r s b c u d n : ℝ} (hb : 0 ≤ b)
    (hr : b ≤ r) (hs : b ≤ s) (hc : 1 ≤ b*c)
    (angle : c^2 ≤ 2-2*u) (distance : d^2 = r^2+s^2-2*r*s*u)
    (hd : 0 ≤ d) (hn : 0 < n) (cause : d ≤ 1-n) : False := by
  have cut := outer_chord hb hr hs angle distance
  have gap : 0 < b*c-d := by linarith
  have pos : 0 < b*c+d := by linarith
  nlinarith [mul_pos gap pos]

assert_no_sorry outer_chord
assert_no_sorry outer_unreachable
assert_no_sorry compensate
assert_no_sorry triangle
assert_no_sorry separate
assert_no_sorry small
end Loom.LateSignal
