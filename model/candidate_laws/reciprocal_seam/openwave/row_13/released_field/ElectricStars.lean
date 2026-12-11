import Std

namespace ReciprocalSeam.ElectricStars

private theorem square_nonneg (x : Int) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · have h' : x ≤ 0 := by omega
    exact Int.mul_nonneg_of_nonpos_of_nonpos h' h'

/-- Three facing readings at a trivalent owner, in one common rational denominator. -/
theorem three_pins (a b c : Int) :
    (a+b+c)*(a+b+c) ≤ 3*(a*a+b*b+c*c) := by
  have e₁ := square_nonneg (a-b)
  have e₂ := square_nonneg (a-c)
  have e₃ := square_nonneg (b-c)
  grind

/-- At two adjacent negative owners the common reading cancels and
there are at most four other pins. Missing pins carry zero. -/
theorem four_pins (a b c d : Int) :
    (a+b+c+d)*(a+b+c+d) ≤ 4*(a*a+b*b+c*c+d*d) := by
  have e₁ := square_nonneg (a-b)
  have e₂ := square_nonneg (a-c)
  have e₃ := square_nonneg (a-d)
  have e₄ := square_nonneg (b-c)
  have e₅ := square_nonneg (b-d)
  have e₆ := square_nonneg (c-d)
  grind

theorem disjoint_negative_owners {a b c d e f k : Int}
    (left : a+b+c = -3*k) (right : d+e+f = -3*k) :
    6*(k*k) ≤ a*a+b*b+c*c+d*d+e*e+f*f := by
  have l := three_pins a b c
  have r := three_pins d e f
  rw [left] at l
  rw [right] at r
  grind

theorem adjacent_negative_owners {a b c d seam k : Int}
    (left : a+b+seam = -3*k) (right : c+d-seam = -3*k) :
    9*(k*k) ≤ a*a+b*b+c*c+d*d := by
  have out : a+b+c+d = -6*k := by omega
  have h := four_pins a b c d
  rw [out] at h
  grind

/-- Six links of magnitude one in raw electric thirds saturate the
disjoint-owner bound for every common denominator. -/
theorem two_stars (k : Int) :
    k*k + k*k + k*k + k*k + k*k + k*k = 6*(k*k) := by omega

/-- A whole negative at a centre and a single positive on a non-neighbour
have disjoint incident pins. Their sum of squared fields is at least
10/3 in raw units; a three-arm star attains 3 in the same units. -/
theorem outside_tip {a b c d e f k : Int}
    (centre : a+b+c = -3*k) (tip : d+e+f = k) :
    10*(k*k) ≤ 3*(a*a+b*b+c*c+d*d+e*e+f*f) := by
  have h := three_pins a b c
  have t := three_pins d e f
  rw [centre] at h
  rw [tip] at t
  grind

end ReciprocalSeam.ElectricStars
