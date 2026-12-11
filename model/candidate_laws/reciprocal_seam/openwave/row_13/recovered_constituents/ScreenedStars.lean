import Std

namespace ReciprocalSeam.ScreenedStars

/-- The lists contain one outward reading on each distinct seam, multiplied by
a common denominator. Boundary readings are oriented into the negative sites. -/
def squares : List Int → Int
  | [] => 0
  | x :: xs => x*x + squares xs

def discrepancies (d : Int) : List Int → Int
  | [] => 0
  | x :: xs => (x-d)*(x-d) + discrepancies d xs

private theorem square_nonneg (x : Int) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · have h' : x ≤ 0 := by omega
    exact Int.mul_nonneg_of_nonpos_of_nonpos h' h'

private theorem sq_sum_nonneg (xs : List Int) : 0 ≤ squares xs := by
  induction xs with
  | nil => simp [squares]
  | cons x xs ih => exact Int.add_nonneg (square_nonneg _) ih

private theorem discrepancy_nonneg (d : Int) (xs : List Int) :
    0 ≤ discrepancies d xs := by
  induction xs with
  | nil => simp [discrepancies]
  | cons x xs ih => exact Int.add_nonneg (square_nonneg _) ih

theorem complete_square (d : Int) (xs : List Int) :
    squares xs = discrepancies d xs + 2*d*xs.sum - (xs.length : Int)*d*d := by
  induction xs with
  | nil => simp [squares, discrepancies]
  | cons x xs ih =>
    simp only [squares, discrepancies, List.sum_cons, List.length_cons, Int.natCast_succ]
    grind

/-- For k lower weak stocks with a measured total of 3k incoming thirds and
at most 3k boundary seams, exact excess over k/6 in physical work units. -/
theorem excess (k d : Int) (boundary other : List Int)
    (incoming : boundary.sum = 3*k*d) :
    squares other + squares boundary - 3*k*d*d =
      squares other + discrepancies d boundary + (3*k - (boundary.length : Int))*d*d := by
  rw [complete_square d boundary, incoming]
  grind

theorem screening_floor (k d : Int) (boundary other : List Int)
    (incoming : boundary.sum = 3*k*d) (trivalent : (boundary.length : Int) ≤ 3*k) :
    3*k*d*d ≤ squares other + squares boundary := by
  have eq := excess k d boundary other incoming
  have hs := sq_sum_nonneg other
  have hd := discrepancy_nonneg d boundary
  have hp : 0 ≤ 3*k - (boundary.length : Int) := by omega
  have hn := Int.mul_nonneg hp (square_nonneg d)
  grind

end ReciprocalSeam.ScreenedStars
