import Mathlib.Data.Real.Archimedean
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

namespace OPH.PairedEchoArea

/-- The physical geometric step for a local Euclidean triangle.  The squared
area of the parallelogram is the determinant of the Gram matrix of its sides. -/
theorem gram_product_cap {u v dot area : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v)
    (_ha : 0 ≤ area) (gram : (2*area)^2 = u^2*v^2-dot^2) : 2*area ≤ u*v := by
  by_contra! ht
  have h := mul_self_lt_mul_self (mul_nonneg hu hv) ht
  nlinarith only [gram, h, sq_nonneg dot]

/-- x and y are twice the stationary arm lengths in light-credits.
The normalized triangle area is at most their product divided by eight. -/
theorem serial_cap {x y area gaps : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (gram : 8*area ≤ x*y) (window : x+y ≤ gaps) : area ≤ gaps^2/32 := by
  have h := mul_self_le_mul_self (add_nonneg hx hy) window
  nlinarith only [gram, h, sq_nonneg (x-y)]

/-- A train of 16 pairs occupies at most 33 one-credit windows. -/
theorem sixteen_pairs {x y area : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (gram : 8*area ≤ x*y) (window : 16*(x+y) ≤ 33) : area ≤ 1089/8192 := by
  have h := serial_cap hx hy gram (gaps := (33:ℝ)/16) (by linarith)
  norm_num at h ⊢
  exact h

/-- No sub-credit endpoint phase survives arbitrarily many serial pairs
under the same range and clock bounds. -/
theorem repeated_cap {x y area : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (gram : 8*area ≤ x*y) (windows : ∀ n : ℕ, (n:ℝ)*(x+y) ≤ 2*n+1) :
    area ≤ 1/8 := by
  have lim : x+y ≤ 2 := by
    by_contra! h
    have hp : 0 < x+y-2 := by linarith
    obtain ⟨n, hn⟩ := exists_nat_gt (1/(x+y-2))
    have hlt := (div_lt_iff₀ hp).mp hn
    nlinarith only [windows n, hlt]
  have h := serial_cap hx hy gram lim
  norm_num at h ⊢
  exact h

end OPH.PairedEchoArea
