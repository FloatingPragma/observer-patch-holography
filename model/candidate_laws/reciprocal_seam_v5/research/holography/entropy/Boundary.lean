import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! Operational v5 capacity and source comparison for a protected sibling seat.
The finite branch and eligibility hypotheses are checked on the worked examples in
boundary.py. An implication for proper area has a separate calibration premise. -/

namespace V5Boundary

open Real
noncomputable section

def entropy (x y z : ℝ) := -(x * log x + y * log y + z * log z)

def grant (x y z : ℝ) := 3/4*x + y + 3/4*z

def work (x z : ℝ) := (x+z)/8

def divTerm (x y : ℝ) := x * log (x/y)

def kl (x y z : ℝ) := divTerm x (1/7) + divTerm y (5/7) + divTerm z (1/7)

theorem response (x y z : ℝ) (hn : x+y+z=1) :
    grant x y z = 1 - 2*work x z := by
  unfold grant work
  linarith

theorem div_formula {x y : ℝ} (hy : 0 < y) :
    divTerm x y = x*log x - x*log y := by
  by_cases h : x = 0
  · simp [h, divTerm]
  unfold divTerm
  rw [log_div h hy.ne', mul_sub]

theorem div_lower {x y : ℝ} (hx : 0 ≤ x) (hy : 0 < y) :
    x-y ≤ divTerm x y := by
  rcases hx.eq_or_lt with h | h
  · rw [← h]
    simp [divTerm, hy.le]
  have a := mul_le_mul_of_nonneg_left (log_le_sub_one_of_pos (div_pos hy h)) h.le
  rw [log_div hy.ne' h.ne', mul_sub, mul_sub, mul_div_cancel₀ _ h.ne'] at a
  rw [div_formula hy]
  linarith

theorem binary_bound (a p q : ℝ) (ha : 0 ≤ a) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hn : p+q=1) :
    a * (-(p*log p + q*log q)) ≤ a * log 2 := by
  apply mul_le_mul_of_nonneg_left _ ha
  have h₁ := div_lower hp (by norm_num : (0:ℝ)<1/2)
  have h₂ := div_lower hq (by norm_num : (0:ℝ)<1/2)
  rw [div_formula (by norm_num : (0:ℝ)<1/2)] at h₁ h₂
  have hlog : log (1/2) = -log 2 := by
    rw [log_div (by norm_num : (1:ℝ) ≠ 0) (by norm_num : (2:ℝ) ≠ 0), log_one]
    ring
  rw [hlog] at h₁ h₂
  have hsum : p*log 2 + q*log 2 = log 2 := by rw [← add_mul, hn, one_mul]
  linarith

theorem binary_equal (a : ℝ) :
    a * (-(1/2*log (1/2) + 1/2*log (1/2))) = a * log 2 := by
  rw [log_div (by norm_num : (1:ℝ) ≠ 0) (by norm_num : (2:ℝ) ≠ 0), log_one]
  ring

theorem finite_response (s₀ s₁ w₀ w₁ a₀ a₁ : ℝ)
    (h₀ : s₀ + 4 * log 5 * a₀ = log 7 + 3 * log 5)
    (h₁ : s₁ + 4 * log 5 * a₁ ≤ log 7 + 3 * log 5)
    (r₀ : a₀ = 1 - 2*w₀) (r₁ : a₁ = 1 - 2*w₁) :
    s₁ - s₀ ≤ 8*log 5*(w₁-w₀) := by
  rw [r₀] at h₀
  rw [r₁] at h₁
  linarith

theorem identity (x y z : ℝ) (hn : x+y+z=1) :
    entropy x y z + 4*log 5*grant x y z = log 7 + 3*log 5 - kl x y z := by
  unfold entropy kl grant
  rw [div_formula (by norm_num : (0:ℝ)<1/7), div_formula (by norm_num : (0:ℝ)<5/7),
    div_formula (by norm_num : (0:ℝ)<1/7),
    log_div (by norm_num : (1:ℝ) ≠ 0) (by norm_num : (7:ℝ) ≠ 0),
    log_div (by norm_num : (5:ℝ) ≠ 0) (by norm_num : (7:ℝ) ≠ 0), log_one]
  linear_combination (3 * log 5 + log 7) * hn

theorem ceiling (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z)
    (hn : x+y+z=1) :
    entropy x y z + 4*log 5*grant x y z ≤ log 7 + 3*log 5 := by
  rw [identity x y z hn]
  unfold kl
  linarith [div_lower hx (by norm_num : (0:ℝ)<1/7),
    div_lower hy (by norm_num : (0:ℝ)<5/7),
    div_lower hz (by norm_num : (0:ℝ)<1/7)]

theorem saturated :
    entropy (1/7) (5/7) (1/7) + 4*log 5*grant (1/7) (5/7) (1/7) =
    log 7 + 3*log 5 := by
  rw [identity _ _ _ (by norm_num)]
  norm_num [kl, divTerm]

theorem single_term (r : ℝ → ℝ) (u : ℝ) (h : HasDerivAt r u 0) (hr : r 0 ≠ 0) :
    HasDerivAt (fun t => r t * log (r t)) (u * (log (r 0) + 1)) 0 := by
  convert h.mul (h.log hr) using 1
  rw [mul_div_cancel₀ _ hr]
  ring

theorem first_law (x y z : ℝ → ℝ) (u v w : ℝ)
    (hx : HasDerivAt x u 0) (hy : HasDerivAt y v 0) (hz : HasDerivAt z w 0)
    (x₀ : x 0 = 1/7) (y₀ : y 0 = 5/7) (z₀ : z 0 = 1/7)
    (norm : u+v+w=0) :
    HasDerivAt (fun t => entropy (x t) (y t) (z t)) (8 * log 5 * work u w) 0 ∧
    HasDerivAt (fun t => grant (x t) (y t) (z t)) (-2 * work u w) 0 ∧
    HasDerivAt (fun t => entropy (x t) (y t) (z t) + 4*log 5*grant (x t) (y t) (z t))
      0 0 := by
  have hs : HasDerivAt (fun t => entropy (x t) (y t) (z t)) (8 * log 5 * work u w) 0 := by
    unfold entropy work
    convert (((single_term x u hx (by rw [x₀]; norm_num)).add
      (single_term y v hy (by rw [y₀]; norm_num))).add
      (single_term z w hz (by rw [z₀]; norm_num))).neg using 1
    have ratio : log (5/7) = log 5 + log (1/7) := by
      rw [log_div (by norm_num : (1:ℝ) ≠ 0) (by norm_num : (7:ℝ) ≠ 0),
        log_div (by norm_num : (5:ℝ) ≠ 0) (by norm_num : (7:ℝ) ≠ 0), log_one]
      ring
    rw [x₀,y₀,z₀,ratio, show v = -u-w by linarith]
    ring
  have ha : HasDerivAt (fun t => grant (x t) (y t) (z t)) (-2 * work u w) 0 := by
    unfold grant work
    convert ((hx.const_mul (3/4)).add hy).add (hz.const_mul (3/4)) using 1
    linarith
  refine ⟨hs,ha,?_⟩
  convert hs.add (ha.const_mul (4*log 5)) using 1
  ring

/-- A separate proper-area measurement and matching regional entropy are required. -/
theorem calibrated_area (dS dA η w ε δ : ℝ)
    (bulk : |dS - 8*log 5*w| ≤ ε)
    (rim : |η*dA - 4*log 5*(-2*w)| ≤ δ) :
    |dS + η*dA| ≤ ε + δ := by
  rw [abs_le] at *
  constructor <;> linarith

end

assert_no_sorry binary_bound
assert_no_sorry binary_equal
assert_no_sorry finite_response
assert_no_sorry response
assert_no_sorry identity
assert_no_sorry ceiling
assert_no_sorry saturated
assert_no_sorry first_law
assert_no_sorry calibrated_area

end V5Boundary
