import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! All surprises in bits. These implications concern one use of a
receiver at the fixed reference. No modular time is assigned by this proof. -/
namespace V5Common.Sky.Variance

/-- Pointwise positivity in a bounded aperture implies a second moment
bound by averaging. It is independent of additive shifts of the reading. -/
theorem point {x w : ℝ} (lo : 0 ≤ x) (hi : x ≤ w) : x^2 ≤ w*x := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hi) lo]

theorem spread {m s w : ℝ} (moment : s ≤ w*m) : 4 * (s-m^2) ≤ w^2 := by
  nlinarith [sq_nonneg (w-2*m)]

/-- Two derivatives of the mean reference surprise. An A or C launch
replaces one blank. The area variation fixes both conditional differences.
The three nonnegative conditional variances need no common bound. -/
theorem tangent {a b c u v w : ℝ}
    (pa : a-b = -15/16) (pc : c-b = 33/16)
    (ha : a^2 ≤ u) (hb : b^2 ≤ v) (hc : c^2 ≤ w) :
    c-a = 3 ∧ b-(7*a+c)/8 = 9/16 ∧
    585/1024 ≤ (7*u+8*v+w)/16 - ((7*a+8*b+c)/16)^2 := by
  have h : (7*a^2+8*b^2+c^2)/16 - ((7*a+8*b+c)/16)^2 = 585/1024 := by
    rw [show a = b-15/16 by linarith, show c = b+33/16 by linarith]
    ring
  exact ⟨by linarith, by linarith, by linarith⟩

/-- Independent evaluation by joint multiplicities in the two registers. -/
theorem readings :
    (4 * (1:ℝ)^2+4*3^2)/8 - ((4*1+4*3)/8)^2 = 1 ∧
    (48 * (3:ℝ)^2+6*5^2+10*6^2)/64 - ((48*3+6*5+10*6)/64)^2 = 1383/1024 := by
  constructor <;> ring

assert_no_sorry tangent
assert_no_sorry spread
assert_no_sorry readings
#print axioms tangent

end V5Common.Sky.Variance
