import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Inversion of the two public incoming-load frequencies among admitted seats.
No rate of admission is supplied to the estimator. -/

namespace Proofs.SeatStock

open Real

theorem recover (x z a q₀ q₂ : ℝ) (hx : 4*a*q₀ = x) (hz : 4*a*q₂ = z)
    (ha : a = 1 - (x+z)/4) (hq : 0 ≤ q₀+q₂) :
    a = 1/(1+(q₀+q₂)) ∧ x = 4*q₀/(1+(q₀+q₂)) ∧ z = 4*q₂/(1+(q₀+q₂)) ∧
    (x+z)/8 = (q₀+q₂)/(2*(1+(q₀+q₂))) := by
  have hp : 0 < 1+(q₀+q₂) := by linarith
  have hs : a*(1+(q₀+q₂)) = 1 := by linarith
  refine ⟨(eq_div_iff hp.ne').2 hs,(eq_div_iff hp.ne').2 ?_,(eq_div_iff hp.ne').2 ?_,
    (eq_div_iff (mul_pos (by norm_num : (0:ℝ)<2) hp).ne').2 ?_⟩
  · rw [← hx]
    linear_combination 4*q₀*hs
  · rw [← hz]
    linear_combination 4*q₂*hs
  · rw [← hx,← hz]
    linear_combination (q₀+q₂)*hs

noncomputable def cost (x : ℝ) := x*log x

noncomputable def localEntropy (r s t : ℝ) := -(cost r + 2*cost s + 2*cost t)

theorem term (p : ℝ → ℝ) (v : ℝ) (h : HasDerivAt p v 0) (hp : p 0 ≠ 0) :
    HasDerivAt (fun t => cost (p t)) (v*(log (p 0)+1)) 0 := by
  unfold cost
  convert h.mul (h.log hp) using 1
  rw [mul_div_cancel₀ _ hp]
  ring

/-- One high-probability admission and four small cells, two per source direction.
The native weights are 24/28, 1/28, 1/28, 1/28, 1/28. -/
theorem stock_entropy (r s t : ℝ → ℝ) (u v w : ℝ)
    (hr : HasDerivAt r u 0) (hs : HasDerivAt s v 0) (ht : HasDerivAt t w 0)
    (r₀ : r 0 = 24/28) (s₀ : s 0 = 1/28) (t₀ : t 0 = 1/28)
    (hn : u+2*v+2*w=0) :
    HasDerivAt (fun i => localEntropy (r i) (s i) (t i))
      (4*log 24*((v+w)/2)) 0 := by
  have h₁ := term r u hr (by rw [r₀]; norm_num)
  have h₂ := term s v hs (by rw [s₀]; norm_num)
  have h₃ := term t w ht (by rw [t₀]; norm_num)
  unfold localEntropy
  convert ((h₁.add (h₂.const_mul 2)).add (h₃.const_mul 2)).neg using 1
  have ratio : log (24/28) = log 24 + log (1/28) := by
    rw [log_div (by norm_num : (24:ℝ) ≠ 0) (by norm_num : (28:ℝ) ≠ 0),
      log_div (by norm_num : (1:ℝ) ≠ 0) (by norm_num : (28:ℝ) ≠ 0),log_one]
    ring
  rw [r₀,s₀,t₀,ratio,show u = -2*v-2*w by linarith]
  ring

theorem stock_gap (w : ℝ) :
    8*log 5*w - 4*log 24*w = 4*log (25/24)*w := by
  have ratio : log (25/24) = log 5 + log 5 - log 24 := by
    rw [log_div (by norm_num : (25:ℝ) ≠ 0) (by norm_num : (24:ℝ) ≠ 0),
      show (25:ℝ)=5*5 by norm_num,log_mul (by norm_num) (by norm_num)]
  rw [ratio]
  ring

theorem common_area (w b ε δ : ℝ) (h₁ : |8*log 5*w + b| ≤ ε)
    (h₂ : |4*log 24*w + b| ≤ δ) : |4*log (25/24)*w| ≤ ε+δ := by
  rw [← stock_gap]
  rw [abs_le] at *
  constructor <;> linarith

theorem separation (w : ℝ) (hw : w ≠ 0) :
    8*log 5*w ≠ 4*log 24*w := by
  apply sub_ne_zero.mp
  rw [stock_gap]
  exact mul_ne_zero (mul_ne_zero (by norm_num) (Real.log_pos (by norm_num)).ne') hw

assert_no_sorry recover
assert_no_sorry stock_entropy
assert_no_sorry stock_gap
assert_no_sorry common_area
assert_no_sorry separation

end Proofs.SeatStock
