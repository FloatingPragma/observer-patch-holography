import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! Scalar consequences of the two measured marginal laws and the displaced
flat-ball kernel. The records, the kernel, enclosure, the common section
and geometry calibration are separate physical premises. -/

namespace ReciprocalSeam.OffsetBalls

/-- A detector outcome that ignores the direction (-2,1) is a stochastic
readout of one bit. u and v are its odd and symmetric response rates. -/
theorem one_bit (u v a d c b : ℝ) (blind : u + 5*v = 3*(a+d)) :
    (1/5+c-b)*a + (1/5+c-b)*d + (3/10+b-2*c)*v + (3/10+b)*u =
    v + (u-v)*(11/30+(c+2*b)/3) := by
  linear_combination (-(1/5+c-b)/3)*blind

theorem enclosure {r d R : ℝ} (hr : 0 < r) (hd : 0 < d) (h : r+d ≤ R) :
    0 < R^2-r^2-d^2 := by
  nlinarith [mul_pos hr hd, mul_nonneg (sub_nonneg.mpr h)
    (show 0 ≤ R+(r+d) by linarith)]

/-- K readings use a common normalization with pi divided out.
Centres are at offsets -d and e along a common line. -/
theorem bracket {r d e L R E D M k l h : ℝ}
    (base : r*k = r^2*E-M)
    (left : L*l = (L^2-d^2)*E-M-2*d*D)
    (right : R*h = (R^2-e^2)*E-M+2*e*D) :
    e*L*l + d*R*h - (e+d)*r*k =
    (e*(L^2-r^2-d^2)+d*(R^2-r^2-e^2))*E := by
  linear_combination e*left + d*right - (e+d)*base

/-- Crossing-only record. The first bracket sees zero in all three
apertures. The second sees zero on the two enlargements only. -/
theorem crossing {E a b s k : ℝ} (ha : 0 < a) (hs : 0 < s) (hk : k < 0)
    (first : 0 = a*E) (second : -s*k = b*E) : False := by
  have zero := (mul_eq_zero.mp first.symm).resolve_left ha.ne'
  rw [zero, mul_zero] at second
  exact (mul_pos_of_neg_of_neg (neg_lt_zero.mpr hs) hk).ne' second

/-- The first bracket fixes each E up to one common multiple of K2.
Eliminate this multiple from the second bracket using two source arms. -/
theorem determinant {a b h t ex ey x y lx ly rx ry kx ky : ℝ}
    (ha : a ≠ 0) (fx : a*ex = b*x) (fy : a*ey = b*y)
    (gx : lx+rx-kx = h*ex) (gy : ly+ry-ky = h*ey)
    (rhs : t = (lx*y-ly*x)+(rx*y-ry*x)) :
    kx*y-ky*x = t := by
  apply mul_left_cancel₀ ha
  linear_combination -h*y*fx + h*x*fy - a*y*gx + a*x*gy - a*rhs

/-- Two lower bounds on the outer determinants, one strictly negative
upper bound on the inner determinant. -/
theorem need_ratio {p q l r k m u : ℝ} (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hl : -m ≤ l) (hr : -m ≤ r) (hk : k ≤ -u) (same : k = p*l+q*r) :
    u ≤ (p+q)*m := by
  nlinarith only [hk, same, mul_le_mul_of_nonneg_left hl hp, mul_le_mul_of_nonneg_left hr hq]

assert_no_sorry one_bit
assert_no_sorry enclosure
assert_no_sorry bracket
assert_no_sorry crossing
assert_no_sorry determinant
assert_no_sorry need_ratio

end ReciprocalSeam.OffsetBalls
