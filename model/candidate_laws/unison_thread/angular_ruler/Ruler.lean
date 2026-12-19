import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite checks on directional probabilities and an ordered pencil.
The distributions, optical normalization and focusing law are hypotheses. -/

namespace Thread.AngularRuler

/-- Given the CDF, a uniform threshold gives the requested signed mean. -/
theorem threshold (x p : ℝ) (cdf : p = (x+1)/2) : 2*p-1=x := by linarith

/-- An activated linear sign response in three directions with the third
the vector sum of the first two must have zero mean contrast. -/
theorem contrast (a b c p q r : ℝ) (hsum : c = a+b)
    (hp : 2*p-1=a) (hq : 2*q-1=b) (hr : 2*r-1=c) :
    (2*p-1)+(2*q-1)-(2*r-1)=0 := by linarith

/-- Joint correlations of the three outcomes are unrestricted.
Here the finite index can run over the eight joint patterns. -/
theorem factor {ι : Type*} [Fintype ι] (p s : ι → ℝ) (b : ℝ)
    (total : ∑ i, p i = 1) (fair : ∑ i, p i*s i = 0) :
    ∑ i, p i * (1 + b*s i) = 1 := by
  have h : ∀ i, p i * (1 + b*s i) = p i + b*(p i*s i) := by intro i; ring
  simp_rw [h]
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, total, fair]
  ring

/-- An ordered concave distance cannot have a strict valley. -/
theorem no_valley (a b c t : ℝ) (ht : 0 ≤ t) (ht' : t ≤ 1)
    (focus : (1-t)*a + t*c ≤ b) : min a c ≤ b := by
  apply le_trans _ focus
  have h := mul_le_mul_of_nonneg_left (min_le_left a c) (sub_nonneg.mpr ht')
  have k := mul_le_mul_of_nonneg_left (min_le_right a c) ht
  linarith

/-- Convert a resolved valley to a uniform relative error requirement. -/
theorem distortion (a b c base mid ε : ℝ)
    (low : (1-ε)*base ≤ a) (up : b ≤ (1+ε)*mid) (high : (1-ε)*base ≤ c)
    (regular : min a c ≤ b) :
    base-mid ≤ ε*(base+mid) := by
  have h := (le_min low high).trans regular
  linarith

assert_no_sorry threshold
assert_no_sorry contrast
assert_no_sorry factor
assert_no_sorry no_valley
assert_no_sorry distortion
#print axioms threshold
#print axioms contrast
#print axioms factor
#print axioms no_valley
#print axioms distortion
end Thread.AngularRuler
