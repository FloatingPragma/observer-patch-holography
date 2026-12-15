import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Consequences of the price floors, the partition estimate and the observed
complete means. The spectral and localization arguments are in the two notes. -/
namespace ReciprocalSeam.ThreeOverlap

theorem unrestricted (q c : ℝ) (floor : 4*(1-c)/3 ≤ q) :
    4028/3087 - 343/22*c^2 ≤ q := by
  have h : 0 ≤ (343/22 : ℝ) * (c-44/1029)^2 :=
    mul_nonneg (by norm_num) (sq_nonneg _)
  linarith

theorem split (q c r : ℝ) (root : r^2 = 5+4*c) (floor : 2*(3-r) ≤ q) :
    331/224 - 343/22*c^2 ≤ q := by
  have h : 0 ≤ (343/22 : ℝ) * (c-11/196)^2 :=
    mul_nonneg (by norm_num) (sq_nonneg _)
  linarith [sq_nonneg (r-16/7)]

/-- The translation means of the two pieces need not agree. -/
theorem combine (p h q c cost qi qs ti ts : ℝ)
    (part : qi+qs ≤ q+cost) (price : h ≤ p)
    (share : ti+ts = (1+c)/2)
    (hi : h*(4028/3087) - 343/22*ti ≤ qi)
    (hs : (1-h)*(331/224) - 343/22*ts ≤ qs) :
    (1-p)*(331/224) + p*(4028/3087) ≤ q+cost+343/22*((1+c)/2) := by
  linarith

/-- Error is an absolute upper allowance on each of the two recorded means. -/
theorem at_34 (p q c err cost : ℝ)
    (bound : (1-p)*(331/224) + p*(4028/3087) ≤ q+cost+343/22*((1+c)/2))
    (price : q ≤ 1.335728398+err) (shift : c ≤ -0.994670387+err)
    (allow : cost ≤ 3*1.41421357*(355/113)^2/33^2) :
    (err = 0 → 0.358413 < p) ∧ (err ≤ 0.0001 → 0.353324 < p) := by
  constructor <;> intro h <;> linarith

/-- Apply only after taking the time mean first, then increasing the cutoff. -/
theorem modes (p q c err : ℝ)
    (bound : (1-p)*(331/224) + p*(4028/3087) ≤ q+343/22*((1+c)/2))
    (price : q ≤ 1.335728398+err) (shift : c ≤ -0.994670387+err) :
    (err = 0 → 0.580863 < p) ∧ (err ≤ 0.0001 → 0.575775 < p) := by
  constructor <;> intro h <;> linarith

assert_no_sorry unrestricted
assert_no_sorry split
assert_no_sorry combine
assert_no_sorry at_34
assert_no_sorry modes

end ReciprocalSeam.ThreeOverlap
