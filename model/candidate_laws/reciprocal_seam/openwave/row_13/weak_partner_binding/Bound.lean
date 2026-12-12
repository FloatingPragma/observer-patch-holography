import Std

set_option autoImplicit false

namespace OPH.WeakPartner

/-- Forty-eight times the joint excess on a seam with signed path counts a,b,c. -/
def cost48 (a b c : Int) : Int :=
  4 * (a-b-c)^2 + (b-a-c)^2 + (c-a-b)^2

private theorem lower_square (x k : Int) (hk : 0 ≤ k)
    (bound : k ≤ x ∨ x ≤ -k) : k * k ≤ x ^ 2 := by
  rw [Int.pow_succ, Int.pow_one]
  rcases bound with pos | neg
  · exact Int.mul_le_mul pos pos hk (by omega)
  · rw [← Int.neg_mul_neg x x]
    exact Int.mul_le_mul (by omega) (by omega) hk (by omega)

private theorem square_nonnegative (x : Int) : 0 ≤ x^2 :=
  lower_square x 0 (by omega) (by omega)

private theorem even_sq (x : Int) (h : x % 2 = 0) (h' : x ≠ 0) : 4 ≤ x^2 :=
  lower_square x 2 (by omega) (by omega)

private theorem odd_sq (x : Int) (h : x % 2 = 1) : 1 ≤ x^2 :=
  lower_square x 1 (by omega) (by omega)

/-- Every occupied seam costs at least 4/48 and every odd seam at least 6/48. -/
theorem edge_floor (a b c : Int) (live : a ≠ 0 ∨ b ≠ 0 ∨ c ≠ 0) :
    4 + 2 * ((a+b+c) % 2) ≤ cost48 a b c := by
  unfold cost48
  by_cases odd : (a+b+c) % 2 = 1
  · have hx := odd_sq (a-b-c) (by omega)
    have hy := odd_sq (b-a-c) (by omega)
    have hz := odd_sq (c-a-b) (by omega)
    omega
  · have hx : 0 ≤ (a-b-c)^2 := square_nonnegative _
    have hy : 0 ≤ (b-a-c)^2 := square_nonnegative _
    have hz : 0 ≤ (c-a-b)^2 := square_nonnegative _
    by_cases h1 : a-b-c = 0
    · by_cases h2 : b-a-c = 0
      · have h3 := even_sq (c-a-b) (by omega) (by omega)
        omega
      · have h3 := even_sq (b-a-c) (by omega) h2
        omega
    · have h3 := even_sq (a-b-c) (by omega) h1
      omega

/-- Sharp limits for 4+1+1 weights and adjacent service pairs. -/
theorem diameter (length matched variance24 : Int) (m : 2 ≤ matched)
    (bound : 2 * length + matched ≤ variance24) : length ≤ variance24 / 2 - 1 := by
  omega

example : cost48 1 0 0 = 6 ∧ cost48 1 1 0 = 4 ∧ cost48 1 1 1 = 6 := by decide

end OPH.WeakPartner
