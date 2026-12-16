import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Positive scores on separate arms for the two real pulse shapes.
The two squared inequalities are the two-column Gram test for a positive
score and the contraction with the spectator's measured overlap. -/
namespace ReciprocalSeam.ArmAction

variable {a b q r c u v ε : ℝ}

/-- r is the real interference contribution. q is the squared modulus
of the off-diagonal score. c is the magnitude of the spectator overlap. -/
theorem interference (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (gram : q ≤ a*b) (phase : r^2 ≤ c^2*q) :
    2*|r| ≤ c*(a+b) := by
  have bound : (2*|r|)^2 ≤ (c*(a+b))^2 := by
    rw [mul_pow, sq_abs]
    nlinarith only [phase, mul_le_mul_of_nonneg_left gram (sq_nonneg c),
      sq_nonneg (c*(a-b))]
  have h := mul_nonneg hc (add_nonneg ha hb)
  by_contra! bad
  nlinarith only [bad, bound, h]

/-- u and v are the blank-divided scores for the plus and minus launches. -/
theorem contrast (hu : u = (a+b)/2+r) (hv : v = (a+b)/2-r)
    (h : 2*|r| ≤ c*(a+b)) : v-u ≤ c*(v+u) := by
  rw [hu, hv]
  linarith only [h, neg_le_abs r]

theorem addScores {s t : ℝ} (e : v-u ≤ c*(v+u)) (d : t-s ≤ c*(t+s)) :
    (v+t)-(u+s) ≤ c*((v+t)+(u+s)) := by
  linarith only [e, d]

/-- The one-sided error assumptions suffice. Taking c = sqrt(1/8)
gives a strictly positive gap even with both local scores added. -/
theorem gap (hc : 0 ≤ c) (small : c ≤ 1) (h : v-u ≤ c*(v+u))
    (plus : u ≤ 1/4+ε) (minus : 3/4-ε ≤ v) : (1/2-c)/2 ≤ ε := by
  linarith only [h, mul_le_mul_of_nonneg_left plus (show 0 ≤ 1+c by linarith),
    mul_le_mul_of_nonneg_left minus (sub_nonneg.mpr small)]

assert_no_sorry interference
assert_no_sorry contrast
assert_no_sorry addScores
assert_no_sorry gap

end ReciprocalSeam.ArmAction
