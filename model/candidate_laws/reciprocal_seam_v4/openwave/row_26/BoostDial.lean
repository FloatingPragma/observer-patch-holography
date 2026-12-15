import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A fixed past window s = log 2. The supplied geodesic formulas give the
two displacements below. Use the squared rest radius m²/4 and radiation
response (4 γ_chord² − 1)/3. The comparison is to a *local* symmetric
quadratic form at the common event, on the same spatial axis and tetrad.
Neither the input response nor its interpretation as a clock is proved here. -/

namespace ReciprocalSeam.BoostDial

noncomputable section

def denom (γ : ℝ) : ℝ := 5/4 - 3*γ/4

def ratio (γ : ℝ) : ℝ :=
  (8 * (1 - denom γ)^2 / denom γ - 1) / (12 * (denom γ)^2)

/-- The signed spatial component u changes sign on reversing direction. -/
theorem interval {γ u m : ℝ} (hu : u^2 = γ^2 - 1) (hd : 0 < denom γ) :
    (m / denom γ - m)^2 - (m * u * (3/4) / denom γ)^2 = m^2 / (2 * denom γ) := by
  field_simp
  unfold denom
  ring_nf
  rw [hu]
  ring

/-- Here T is the flat chart time displacement and L is the squared chord
duration. This reduction uses the congruent rest chord duration m. -/
theorem chord {γ m T L : ℝ} (hd : 0 < denom γ) (hm : 0 < m)
    (ht : T = m / denom γ - m) (hl : L = m^2 / (2 * denom γ)) :
    (L / m^2)^2 * ((4 * (T^2 / L) - 1) / 3) = ratio γ := by
  rw [ht, hl]
  unfold ratio
  field_simp
  ring

/-- Restriction of a symmetric form to a time-space plane. -/
def localForm (a b c γ u : ℝ) : ℝ := a * γ^2 + 2 * b * γ * u + c * u^2

theorem even_part (a b c : ℝ) {γ u : ℝ} (hu : u^2 = γ^2 - 1) :
    (localForm a b c γ u + localForm a b c γ (-u)) / 2 =
      -c + (a + c) * γ^2 := by
  unfold localForm
  rw [neg_sq, hu]
  ring

def contrast (x y z : ℝ) : ℝ := 29*x - 81*y + 52*z

theorem null (A B : ℝ) :
    contrast (A+B*1^2) (A+B*(7/6)^2) (A+B*(5/4)^2) = 0 := by
  unfold contrast
  ring

theorem readings :
    ratio 1 = 1 ∧ ratio (7/6) = 352/81 ∧ ratio (5/4) = 1184/125 ∧
    contrast (ratio 1) (ratio (7/6)) (ratio (5/4)) = 21193/125 ∧
    0 < contrast (ratio 1) (ratio (7/6)) (ratio (5/4)) := by
  norm_num [contrast, ratio, denom]

/-- Lower bound for a common absolute discrepancy, allowing error on rest. -/
theorem separation {A B ε : ℝ}
    (h₀ : |ratio 1 - (A + B * 1^2)| ≤ ε)
    (h₁ : |ratio (7/6) - (A + B * (7/6)^2)| ≤ ε)
    (h₂ : |ratio (5/4) - (A + B * (5/4)^2)| ≤ ε) :
    21193/20250 ≤ ε := by
  have h := readings.2.2.2.1
  have hz := null A B
  unfold contrast at h hz
  linarith only [h, hz, (abs_le.mp h₀).2, (abs_le.mp h₁).1, (abs_le.mp h₂).2]

theorem sharp :
    ∃ A B : ℝ, ∀ γ ∈ ({1, 7/6, 5/4} : Set ℝ),
      |ratio γ - (A + B * γ^2)| = 21193/20250 := by
  refine ⟨-61187/4050, 5648/375, ?_⟩
  intro γ h
  rcases h with rfl | rfl | rfl <;> norm_num [ratio, denom, abs_of_neg, abs_of_pos]

/-- If normalization fixes the rest comparison exactly, only the other
two errors can contribute. -/
theorem normalized_separation {A B ε : ℝ}
    (h₀ : ratio 1 = A + B * 1^2)
    (h₁ : |ratio (7/6) - (A + B * (7/6)^2)| ≤ ε)
    (h₂ : |ratio (5/4) - (A + B * (5/4)^2)| ≤ ε) :
    21193/16625 ≤ ε := by
  have h := readings.2.2.2.1
  have hz := null A B
  unfold contrast at h hz
  linarith only [h, hz, h₀, (abs_le.mp h₁).1, (abs_le.mp h₂).2]

theorem normalized_sharp :
    ∃ A B : ℝ, ratio 1 = A + B * 1^2 ∧
      |ratio (7/6) - (A + B * (7/6)^2)| = 21193/16625 ∧
      |ratio (5/4) - (A + B * (5/4)^2)| = 21193/16625 := by
  refine ⟨-1764839/149625, 1914464/149625, ?_⟩
  norm_num [ratio, denom, abs_of_neg, abs_of_pos]

assert_no_sorry interval
assert_no_sorry chord
assert_no_sorry even_part
assert_no_sorry null
assert_no_sorry readings
assert_no_sorry separation
assert_no_sorry sharp
assert_no_sorry normalized_separation
assert_no_sorry normalized_sharp

end
end ReciprocalSeam.BoostDial
