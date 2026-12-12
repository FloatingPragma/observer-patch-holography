import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar consequences for the same static optical metric on all stations.
The rank argument and the hyperbolic distance law are derived in README. -/
namespace ReciprocalSeam.ClockRing

/-- The two possible nonconstant harmonics of the squared five-cycle
distance table. A vanishing pair forces the diagonal/side ratio. -/
theorem harmonic {φ b : ℝ} (p : 1 < φ) (gold : φ^2 = φ + 1)
    (more : 1 < b)
    (zero : (φ - 1) - φ*b^2 = 0 ∨ -φ + (φ - 1)*b^2 = 0) :
    b = φ := by
  have hb : 1 < b^2 := by nlinarith
  rcases zero with h | h
  · nlinarith only [h, p, hb, mul_pos (show 0 < φ by linarith) (show 0 < b^2-1 by linarith)]
  · have eq : b^2 = φ^2 := by
      linear_combination φ * h - b^2 * gold
    nlinarith

/-- Once the ratio is fixed, two admissible hyperbolic cosines coincide. -/
theorem unique_cosine {x y b : ℝ} (hx : 1 ≤ x) (hy : 1 ≤ y)
    (h₁ : 4*x^2 - 1 = 2*b*x) (h₂ : 4*y^2 - 1 = 2*b*y) :
    x = y := by
  have eq : (x-y)*(4*x*y+1) = 0 := by linear_combination y*h₁ - x*h₂
  rcases mul_eq_zero.mp eq with e|e
  · linarith
  · nlinarith

/-- The pole and the five vertices contribute squared inner products
totalling two on any additional unit vector. Each positive integer delay
below the diameter would contribute 1/5, or u for a delay of one. -/
theorem no_seventh (n : ℕ) {u : ℝ} (lo : 3/4 < u) (hi : u < 4/5)
    (frame : (n:ℝ)*u + (6-(n:ℝ))/5 = 2) : False := by
  have hn : 0 ≤ (n:ℝ) := Nat.cast_nonneg n
  by_cases h : n ≤ 1
  · have h' : (n:ℝ) ≤ 1 := by exact_mod_cast h
    nlinarith
  · have m : 2 ≤ n := Nat.succ_le_of_lt (Nat.lt_of_not_ge h)
    have m' : 2 ≤ (n:ℝ) := by exact_mod_cast m
    nlinarith

/-- Even an unknown positive delay specific to the intermediate
station cannot remove both additive triangles of the seventh port. -/
theorem delay_zero {x y z m : ℝ} (clock : x+y=z) (nonneg : 0 ≤ m)
    (triangle : z ≤ x+y-2*m) : m = 0 := by linarith

/-- Squared triangle inequality in the tangent space, with angles
at station 0 toward 6,3,4, already allowing clock errors. -/
theorem separated {a b c : ℝ} (ha : 1+a ≤ 87/4000) (hb : 1+b ≤ 87/4000)
    (hc : 11/100 ≤ 1-c) (norm : 1-c ≤ 2*((1+a)+(1+b))) : False := by
  linarith

assert_no_sorry harmonic
assert_no_sorry unique_cosine
assert_no_sorry no_seventh
assert_no_sorry delay_zero
assert_no_sorry separated
end ReciprocalSeam.ClockRing
