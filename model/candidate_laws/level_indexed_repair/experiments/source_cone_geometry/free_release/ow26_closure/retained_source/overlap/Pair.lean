import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace OPH.RestWorkPair

/-- q is the total weight of the two equal readings on two fair binary
detectors, shared equally within each of the two classes. -/
noncomputable def mean (q k00 k01 k10 k11 : ℝ) : ℝ :=
  (q*(k00+k11)+(1-q)*(k01+k10))/2

theorem additive_blind (q f₀ f₁ g₀ g₁ : ℝ) :
    mean q (f₀+g₀) (f₀+g₁) (f₁+g₀) (f₁+g₁) = (f₀+f₁+g₀+g₁)/2 := by
  unfold mean
  ring

theorem mean_pair_change (p q same diff : ℝ) :
    mean q same diff diff same - mean p same diff diff same = (q-p)*(same-diff) := by
  unfold mean
  ring

/-- At a reference with pair odds 3:1, the diagonal surprisal falls by log 3. -/
theorem score_gap :
    -Real.log (3/8 : ℝ) - (-Real.log (1/8 : ℝ)) = -Real.log 3 := by
  have h : (3/8 : ℝ)=3*(1/8) := by ring
  rw [h,Real.log_mul (by norm_num) (by norm_num)]
  ring

/-- Sharp additive approximation bound. The alternating sum of the four
errors equals twice the signed gap, independent of all four local offsets. -/
theorem additive_error (f₀ f₁ g₀ g₁ same diff e : ℝ)
    (h00 : |same-(f₀+g₀)|≤e) (h01 : |diff-(f₀+g₁)|≤e)
    (h10 : |diff-(f₁+g₀)|≤e) (h11 : |same-(f₁+g₁)|≤e) :
    |same-diff|≤2*e := by
  obtain ⟨a,b⟩ := abs_le.mp h00
  obtain ⟨c,d⟩ := abs_le.mp h01
  obtain ⟨f,g⟩ := abs_le.mp h10
  obtain ⟨h,i⟩ := abs_le.mp h11
  apply abs_le.mpr
  constructor <;> linarith

assert_no_sorry additive_blind
assert_no_sorry mean_pair_change
assert_no_sorry score_gap
assert_no_sorry additive_error
end OPH.RestWorkPair
