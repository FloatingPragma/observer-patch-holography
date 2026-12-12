import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
One receiver compares two line drifts. The bounds on the cosmological
predictions are inputs. This checks the finite readout and error propagation.
-/
namespace AcousticScale

/-- Each drift decreases with the matter fraction. The low-redshift line
and high-redshift line must use the same interval of matter fractions. -/
theorem enclosing_bin {a b x y u v k : ℝ} (hk : 0 ≤ k)
    (ha : a ≤ x) (hu : x ≤ u) (hb : b ≤ y) (hv : y ≤ v) :
    a - k*v ≤ x - k*y ∧ x - k*y ≤ u - k*b := by
  constructor
  · exact sub_le_sub ha (mul_le_mul_of_nonneg_left hv hk)
  · exact sub_le_sub hu (mul_le_mul_of_nonneg_left hb hk)

/-- An error budget on each line, with no assumption of independent errors. -/
theorem reading {x y X Y k e : ℝ} (hk : 0 ≤ k)
    (hx : -e ≤ X - x ∧ X - x ≤ e) (hy : -e ≤ Y - y ∧ Y - y ≤ e) :
    -(1+k)*e ≤ (X-k*Y) - (x-k*y) ∧ (X-k*Y) - (x-k*y) ≤ (1+k)*e := by
  have lo := mul_le_mul_of_nonneg_left hy.1 hk
  have hi := mul_le_mul_of_nonneg_left hy.2 hk
  constructor <;> linarith

/-- No single pair of measurements within the stated errors can belong to both
predictions. The rate, clock map and survey region enter through the gap. -/
theorem separate {x y u v X Y k e : ℝ} (hk : 0 ≤ k)
    (gap : 2*(1+k)*e < (u-k*v) - (x-k*y))
    (hx : -e ≤ X - x ∧ X - x ≤ e) (hy : -e ≤ Y - y ∧ Y - y ≤ e)
    (hu : -e ≤ X - u ∧ X - u ≤ e) (hv : -e ≤ Y - v ∧ Y - v ≤ e) : False := by
  linarith [(reading hk hx hy).2, (reading hk hu hv).1]

/-- Conservative common envelopes for the two DESI reductions. -/
theorem two_lines {x y u v X Y k : ℝ} (hk : 0 ≤ k) (hk' : k ≤ 0.398)
    (left : x-k*y ≤ 4.4134) (right : 4.4500 ≤ u-k*v)
    (hx : -0.013 ≤ X - x ∧ X - x ≤ 0.013) (hy : -0.013 ≤ Y - y ∧ Y - y ≤ 0.013)
    (hu : -0.013 ≤ X - u ∧ X - u ≤ 0.013) (hv : -0.013 ≤ Y - v ∧ Y - v ≤ 0.013) :
    False := by
  exact separate hk (by linarith) hx hy hu hv

theorem common_bias (x y k b : ℝ) :
    (x+b) - k*(y+b) = x - k*y + (1-k)*b := by ring

end AcousticScale
