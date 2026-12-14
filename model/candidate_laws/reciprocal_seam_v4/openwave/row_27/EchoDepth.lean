import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Endpoint comparisons on a fixed preparation and static clock intervals.
The measured transfer equations and the common event identification are hypotheses. -/

namespace ReciprocalSeam.EchoDepth

/-- Recover all three contact changes and the weighted sum from two signed
hits and one even quadrature. -/
theorem endpoint {o m i T₁ T₅ F₃ Q : ℝ}
    (h₁ : T₁ = -o) (h₅ : T₅ = -o/8 - m/2 + i/8)
    (h₃ : F₃ = -o/2 + m/4) (hQ : Q = 10*o + 4*m + 2*i) :
    o = -T₁ ∧ m = 4*F₃ - 2*T₁ ∧ i = 8*T₅ + 16*F₃ - 9*T₁ ∧
      Q = 16*T₅ + 48*F₃ - 36*T₁ := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith

/-- The initial clock offset is arbitrary. The first and last shared
contacts bound the accumulated drift. -/
theorem clock {u v K offset : ℝ} (hK : 0 ≤ K)
    (first : -v ≤ offset ∧ offset ≤ u)
    (last : -v ≤ offset + K*(v-u) ∧ offset + K*(v-u) ≤ u) :
    K * |v-u| ≤ u + v := by
  have h : |K*(v-u)| ≤ u + v := by
    apply abs_le.mpr
    constructor <;> linarith [first.1, first.2, last.1, last.2]
  rwa [abs_mul, abs_of_nonneg hK] at h

/-- Sharpness for these two interval constraints alone. The centred offset
splits the accumulated drift equally between the two extremes. -/
theorem possible_offset {u v K : ℝ} (hK : 0 ≤ K)
    (bound : K * |v-u| ≤ u + v) :
    ∃ offset : ℝ, (-v ≤ offset ∧ offset ≤ u) ∧
      (-v ≤ offset + K*(v-u) ∧ offset + K*(v-u) ≤ u) := by
  have h : |K*(v-u)| ≤ u + v := by
    rwa [abs_mul, abs_of_nonneg hK]
  obtain ⟨lo, hi⟩ := abs_le.mp h
  refine ⟨(u-v-K*(v-u))/2, ⟨?_, ?_⟩, ⟨?_, ?_⟩⟩ <;> linarith

theorem ratio {u v K : ℝ} (hu : 0 < u) (hK : 1 < K)
    (bound : K * |v-u| ≤ u + v) :
    (K-1)/(K+1) ≤ v/u ∧ v/u ≤ (K+1)/(K-1) := by
  have h : |K*(v-u)| ≤ u + v := by
    rwa [abs_mul, abs_of_nonneg (show 0 ≤ K by linarith)]
  obtain ⟨lo, hi⟩ := abs_le.mp h
  constructor
  · rw [div_le_div_iff₀ (by linarith) hu]
    linarith
  · rw [div_le_div_iff₀ hu (by linarith)]
    linarith

theorem relative_drift {u v K : ℝ} (hs : 0 < v+u) (hK : 0 < K)
    (bound : K * |v-u| ≤ u + v) :
    |2*(v-u)/(v+u)| ≤ 2/K := by
  rw [abs_div, abs_mul, abs_of_pos hs, abs_of_pos (show (0 : ℝ) < 2 by norm_num),
    div_le_div_iff₀ hs hK]
  linarith

/-- Finite difference of the symmetric fractional drift, with a common
reference duration. No differentiability assumption is needed. -/
theorem finite_slope {u v a b r δ : ℝ} (hu : u = r + δ*a) (hv : v = r + δ*b)
    (hd : δ ≠ 0) (hs : v+u ≠ 0) :
    2*(v-u)/(v+u)/δ = 2*(b-a)/(v+u) := by
  field_simp
  rw [hu, hv]
  ring

assert_no_sorry endpoint
assert_no_sorry clock
assert_no_sorry possible_offset
assert_no_sorry ratio
assert_no_sorry relative_drift
assert_no_sorry finite_slope

end ReciprocalSeam.EchoDepth
