import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Scalar steps of the material receiver test. The derivation of the
diagonal response and the Kraus expansion is in README.md. -/
namespace ReciprocalSeam.OW04.MaterialSignal

theorem two_products (a b c p : ℝ) (h : 4*p = 1-a-b+c) (hp : 0 ≤ p) :
    (a+b)/2 ≤ (1+a+b+c)/4 := by linarith

theorem recovery (a b c t r q p f : ℝ)
    (h : 4*p = 1-a-b+c) (hp : 0 ≤ p)
    (hf : f = (1+a+b+c)/4 + t*r/2 + q) (hq : 0 ≤ q) (hr : |r| ≤ 1) :
    (a+b-|t|)/2 ≤ f := by
  have ht := mul_le_mul_of_nonneg_left hr (abs_nonneg t)
  rw [← abs_mul, mul_one] at ht
  linarith [two_products a b c p h hp, (abs_le.mp ht).1]

theorem counts (a b t x y z e f : ℝ)
    (ha : |a-x| ≤ e) (hb : |b-y| ≤ e) (ht : |t-z| ≤ e)
    (hf : (a+b-|t|)/2 ≤ f) : (x+y-|z|-3*e)/2 ≤ f := by
  have hu := abs_add_le (t-z) z
  rw [sub_add_cancel] at hu
  linarith [(abs_le.mp ha).1, (abs_le.mp hb).1]

theorem classical (dot mean : ℝ) (h : dot ≤ 1) (hm : 6*mean = 3 + dot) :
    mean ≤ 2/3 := by linarith

assert_no_sorry two_products
assert_no_sorry recovery
assert_no_sorry counts
assert_no_sorry classical
end ReciprocalSeam.OW04.MaterialSignal
