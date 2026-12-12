import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Scalar parts of the phase visibility bounds. Locality of the nested
commutator and the two zero-current cuts per half are argued in NOTE.md. -/
namespace ReciprocalSeam.Translation

def loss (xs : List ℤ) : ℤ := (xs.map fun x => 1 - x).sum

theorem account (xs : List ℤ) : (xs.length : ℤ) = xs.sum + loss xs := by
  induction xs with
  | nil => simp [loss]
  | cons h t ih =>
    unfold loss at *
    simp only [List.length_cons, List.sum_cons, List.map_cons, Nat.cast_add, Nat.cast_one]
    omega

theorem nonnegative (xs : List ℤ) (step : ∀ x ∈ xs, x ≤ 1) : 0 ≤ loss xs := by
  induction xs with
  | nil => simp [loss]
  | cons x t ih =>
    have hx := step x (by simp)
    have ht := ih (fun a ha => step a (by simp [ha]))
    unfold loss at *
    simp only [List.map_cons, List.sum_cons]
    omega

theorem anyLanding (xs : List ℤ) (step : ∀ x ∈ xs, x ≤ 1)
    (translate : xs.sum = 2 * 16) : 32 ≤ xs.length := by
  have := account xs
  have := nonnegative xs step
  omega

/-- Each bridge costs one. If the only inner bridge carries zero net
occupancy then the two cuts in that half cost at least two more.
If there is only one outer bridge then its outside cut costs one. -/
theorem half (a b z : ℕ) (inner : 1 ≤ a) (outer : 1 ≤ b)
    (pairCuts : a = 1 → 2 ≤ z) (outerCut : b = 1 → 1 ≤ z) :
    4 ≤ a + b + z := by omega

theorem centroid (xs : List ℤ) (translate : xs.sum = 2 * 16)
    (left right : ℕ) (l : 4 ≤ left) (r : 4 ≤ right)
    (budget : (left : ℤ) + right ≤ loss xs) : 40 ≤ xs.length := by
  have := account xs
  omega

theorem weight :
    (14 / 40320 : ℝ) * (30 / 720)^4 / 2^32 = 1 / 4103905160441364480 := by
  norm_num

assert_no_sorry anyLanding
assert_no_sorry half
assert_no_sorry centroid
assert_no_sorry weight
end ReciprocalSeam.Translation
