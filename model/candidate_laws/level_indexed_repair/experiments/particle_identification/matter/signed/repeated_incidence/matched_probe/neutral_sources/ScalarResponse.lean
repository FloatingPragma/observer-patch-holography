import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace NeutralSources

/-- Subtract the interpolated end probes from the middle probe. -/
def gap (t a b c : ℝ) := b - t*a - (1-t)*c

/-- Arbitrary source offsets and a single factorized interaction disappear. -/
theorem scalar_gap (t left right x offset u v w : ℝ) :
    gap t (offset+u+x*left) (offset+v+x*(t*left+(1-t)*right))
      (offset+w+x*right) = gap t u v w := by
  unfold gap
  ring

/-- Propagate a uniform error on all three paid prices. -/
theorem gap_error {t a b c A B C ε : ℝ} (ht : 0 ≤ t) (ht' : t ≤ 1)
    (ha : |a-A| ≤ ε) (hb : |b-B| ≤ ε) (hc : |c-C| ≤ ε) :
    |gap t a b c - gap t A B C| ≤ 2*ε := by
  obtain ⟨a₁,a₂⟩ := abs_le.mp ha
  obtain ⟨b₁,b₂⟩ := abs_le.mp hb
  obtain ⟨c₁,c₂⟩ := abs_le.mp hc
  have h : 0 ≤ 1-t := by linarith
  unfold gap
  apply abs_le.mpr
  constructor
  · nlinarith [mul_le_mul_of_nonneg_left a₂ ht, mul_le_mul_of_nonneg_left c₂ h]
  · nlinarith [mul_le_mul_of_nonneg_left a₁ ht, mul_le_mul_of_nonneg_left c₁ h]

/-- The three measured row gaps of a permutation table cannot all agree
within the propagated price error unless that error per cell is at least 3/8. -/
theorem minimum_error {t common ε : ℝ}
    (left : |gap t 1 0 0 - common| ≤ 2*ε)
    (middle : |gap t 0 1 0 - common| ≤ 2*ε)
    (right : |gap t 0 0 1 - common| ≤ 2*ε) : (3:ℝ)/8 ≤ ε := by
  obtain ⟨l,_⟩ := abs_le.mp left
  obtain ⟨_,m⟩ := abs_le.mp middle
  obtain ⟨r,_⟩ := abs_le.mp right
  unfold gap at l m r
  linarith

end NeutralSources
