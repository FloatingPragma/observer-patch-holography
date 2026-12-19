import Mathlib.Data.Real.Basic
import Mathlib.Util.AssertNoSorry
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/-! Conditional comparisons on the deadline and the flux.
The detector law, support assignments and differential identities
are separate hypotheses. -/
namespace Spindle.Transit

def gap (a b : ℕ) : ℕ := (a-b) + (b-a)

/-- At a non-intervened contact the two comparisons use the same winner.
Summing the absolute differences on one side over both possible answers
gives exactly the absolute difference of incoming totals. -/
theorem coupled :
    ∀ a b : Fin 5, gap (a.val / 2) (b.val / 2) +
      gap ((a.val + 1) / 2) ((b.val + 1) / 2) =
      gap a.val b.val := by decide

/-- Either radial direction through a point of depth x. The longer
continuation within the observed interval has length at least t/2. -/
theorem slab (w f x y t : ℝ) (hf : 0 ≤ f) (hx : 0 ≤ x) (ht : 0 < t)
    (hy : t ≤ 2*y) (concave : y*f ≤ (x+y)*w) :
    t*f ≤ (t+2*x)*w := by
  have p : 0 < x+y := by linarith
  have h : (x+y)*(t*f) ≤ (x+y)*((t+2*x)*w) := by
    have a : 0 ≤ x*f := mul_nonneg hx hf
    nlinarith [mul_le_mul_of_nonneg_left hy a,
      mul_le_mul_of_nonneg_left concave (show 0 ≤ t+2*x by linarith)]
  exact le_of_mul_le_mul_left h p

/-- z is twice the maximum inward excursion divided by elapsed time. -/
theorem excursion (z : ℝ) (h : 0 ≤ z) :
    16*(1-z^2)*(1+z)^2 ≤ 27 := by
  have id : 27 - 16*(1-z^2)*(1+z)^2 =
      (2*z-1)^2*(4*z^2+12*z+11) := by ring
  have b : 0 ≤ (2*z-1)^2*(4*z^2+12*z+11) := by positivity
  linarith

/-- Even the enlarged incoming supports with a floor of eleven
need more than the three allowed periods. -/
theorem deadline (z t q : ℝ) (hz : 0 ≤ z) (h : z ≤ 1)
    (t0 : 0 ≤ t) (stop : t ≤ 3) (travel : 4 ≤ q)
    (cost : q^2 ≤ t^2*((1-z^2)*(1+z)^2)) : False := by
  have a : 0 ≤ (1-z^2)*(1+z)^2 :=
    mul_nonneg (by nlinarith) (sq_nonneg _)
  have b : t^2 ≤ 9 := by nlinarith
  have c : 16 ≤ q^2 := by linarith [sq_nonneg (q-4)]
  linarith only [cost, c, mul_le_mul_of_nonneg_right b a, excursion z hz]

/-- The centre return can visit no radius above 1.5. -/
theorem centre (t u r : ℝ) (outward : r ≤ t) (inward : r ≤ u)
    (budget : t+u ≤ 3) : 2*r ≤ 3 := by linarith

/-- A nonzero difference of two flux readings forces at least one
nonzero field value if the two apertures have area at most A. -/
theorem field (f p q A m : ℝ) (low : 2*f ≤ p-q)
    (plus : p ≤ A*m) (minus : -q ≤ A*m) : f ≤ A*m := by linarith

/-- For ordinary Maxwell stress, the six null contractions sum to
four times squared electric plus magnetic field. Additional sources
are assumed nonnegative on these rays. R bounds all six Ricci readings.
k is the positive gravitational coupling. -/
theorem focus (k e b R : ℝ) (hk : 0 < k) (hb : 0 ≤ b)
    (balance : k*(4*(e^2+b)) ≤ 6*R) : 2*k*e^2 ≤ 3*R := by
  nlinarith [mul_nonneg hk.le hb]

theorem flat (k e b : ℝ) (hk : 0 < k) (he : 0 < e) (hb : 0 ≤ b)
    (balance : k*(4*(e^2+b)) ≤ 6*0) : False := by
  have pos : 0 < 2*k*e^2 := by positivity
  linarith [focus k e b 0 hk hb balance]

assert_no_sorry coupled
assert_no_sorry slab
assert_no_sorry excursion
assert_no_sorry deadline
assert_no_sorry centre
assert_no_sorry field
assert_no_sorry focus
assert_no_sorry flat
#print axioms coupled
#print axioms slab
#print axioms deadline
#print axioms flat
end Spindle.Transit
