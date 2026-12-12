import Std

/-!
For each opposite assignment pair take signed differences in whole charge units.
Use the outward direction on a cut, reversed if necessary. Integer common
weights can represent any rational distribution of records.
-/

namespace ReciprocalSeam.PartnerProfile

def cost (xs : List Int) : Int := (xs.map fun z => z * z).sum

theorem edge (z : Int) : z ≤ z * z := by
  by_cases h : 0 ≤ z
  · by_cases hz : z = 0
    · simp [hz]
    have r := Int.mul_le_mul_of_nonneg_left (by omega : (1 : Int) ≤ z) h
    simpa using r
  · have r := Int.mul_nonneg_of_nonpos_of_nonpos (by omega : z ≤ 0) (by omega : z ≤ 0)
    omega

theorem cut (xs : List Int) : xs.sum ≤ cost xs := by
  induction xs with
  | nil => simp [cost]
  | cons x xs ih =>
    rw [List.sum_cons]
    have h : cost (x :: xs) = x * x + cost xs := by simp [cost]
    rw [h]
    exact Int.add_le_add (edge x) ih

/-- Disjoint single-owner cuts at A and C, each oriented towards positive difference. -/
theorem ordinary (a c : List Int) (h : a.sum = 1) (k : c.sum = 1) :
    2 ≤ cost a + cost c := by
  have i := cut a
  have j := cut c
  omega

/-- With C and the probe both upper, orient the three boundaries inwards. -/
theorem distant (x y z : List Int)
    (hx : x.sum = 2) (hy : y.sum = 2) (hz : z.sum = 2) :
    6 ≤ cost x + cost y + cost z := by
  have a := cut x
  have b := cut y
  have c := cut z
  omega

private theorem square (x : Int) : 0 ≤ x * x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)

/-- x and y are the two signs on one link, m the overall mean.
Clear the common rational denominator before using this inequality. -/
theorem spread (x y m : Int) :
    (x-y)*(x-y) ≤ 2*((x-m)*(x-m)+(y-m)*(y-m)) := by
  have q := square (x+y-2*m)
  grind

/-- w = 8 N V, j = N times the neutral AB reading in thirds,
    f counts the C minority. V includes any extra scatter across pair means. -/
theorem profile (n f w j : Int)
    (near_cost far_cost : Int)
    (near : 2 * (n - f) ≤ near_cost) (far : 6 * f ≤ far_cost)
    (observed : near_cost + far_cost ≤ w)
    (charge : j = (n - f) - 2 * f) :
    10 * n - 3 * w ≤ 4 * j ∧ (3 * w < 10 * n → 0 < j ∧ -j < 0) := by
  omega

/-- Direct transfers change only the probe link. Add a common circulation k
    in thirds, with x the neutral value. The signed work in eighteenths
    shifts by -6 k. -/
theorem winding (x k : Int) :
    (x + k) ^ 2 - (x + 3 + k) ^ 2 = x ^ 2 - (x + 3) ^ 2 - 6 * k := by
  grind

/-- The calibrated spatial response on each real or imaginary part of a
zero-sum triple. Multiplication by the positive minor clears the denominator. -/
theorem resolution (a b c x y : Int)
    (h : 0 ≤ a + c) (k : 0 ≤ b + c) (det : 0 ≤ (a+c)*(b+c) - c*c) :
    0 ≤ a*x*x + b*y*y + c*(-x-y)*(-x-y) := by
  by_cases ha : a+c = 0
  · rw [ha] at det
    simp at det
    have hcc := square c
    have hc : c = 0 := by
      have he : c*c = 0 := by omega
      rcases Int.mul_eq_zero.mp he with h1 | h2
      · exact h1
      · exact h2
    have hz := Int.mul_nonneg (show 0 ≤ b by omega) (square y)
    have h0 : a = 0 := by omega
    grind
  · have hs := square ((a+c)*x+c*y)
    have hd := Int.mul_nonneg det (square y)
    have hi : (a+c)*(a*x*x+b*y*y+c*(-x-y)*(-x-y)) =
        ((a+c)*x+c*y)*((a+c)*x+c*y) + ((a+c)*(b+c)-c*c)*(y*y) := by grind
    by_cases hn : 0 ≤ a*x*x+b*y*y+c*(-x-y)*(-x-y)
    · exact hn
    have hn' : a*x*x+b*y*y+c*(-x-y)*(-x-y) < 0 := by omega
    have hneg := Int.mul_neg_of_pos_of_neg (show 0 < a+c by omega) hn'
    omega

end ReciprocalSeam.PartnerProfile
