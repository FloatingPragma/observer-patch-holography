import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! First variations on the three source-exposure directions. The input rows
are sixteen times the entropy derivatives, obtained from the retained classes.
The area and volume rows and every per-apparatus coefficient are arbitrary. -/
namespace OPH.SharedBoundary

structure Row where
  first : ℝ
  second : ℝ
  third : ℝ

def det (a b c : Row) : ℝ :=
  a.first * (b.second * c.third - b.third * c.second) -
  a.second * (b.first * c.third - b.third * c.first) +
  a.third * (b.first * c.second - b.second * c.first)

def combine (s t : ℝ) (a v : Row) : Row :=
  ⟨s*a.first+t*v.first, s*a.second+t*v.second, s*a.third+t*v.third⟩

theorem two_readings (a v : Row) (s t u w x y : ℝ) :
    det (combine s t a v) (combine u w a v) (combine x y a v) = 0 := by
  unfold det combine
  ring

noncomputable def silent : Row := ⟨Real.log 3, -(Real.log 3), Real.log 3⟩
noncomputable def oneLabel : Row := ⟨0, -(Real.log 4), 0⟩
noncomputable def twoLabels : Row :=
  ⟨Real.log 7, -(Real.log 4 + Real.log 7), -(Real.log 7)⟩

theorem measured_det :
    det silent oneLabel twoLabels = 2 * Real.log 3 * Real.log 4 * Real.log 7 := by
  unfold det silent oneLabel twoLabels
  ring

theorem no_common_area_volume (a v : Row) (s t u w x y : ℝ) :
    ¬(silent = combine s t a v ∧ oneLabel = combine u w a v ∧
      twoLabels = combine x y a v) := by
  rintro ⟨h₁, h₂, h₃⟩
  have h := measured_det
  rw [h₁, h₂, h₃, two_readings] at h
  have hpos : 0 < 2 * Real.log 3 * Real.log 4 * Real.log 7 := by positivity
  linarith

/-! A ceiling evaluated at just the two measured exposures. No derivatives,
volume parametrization or relation between different observers' clocks. -/
theorem finite_capacity (s₀ s₁ a₀ a₁ c₀ c₁ η : ℝ)
    (ceiling : s₁ + η * a₁ ≤ c₁) :
    (s₁ - s₀) - (c₀ - s₀ - η * a₀) ≤ (c₁ - c₀) + η * (a₀ - a₁) := by
  linarith only [ceiling, mul_sub η a₀ a₁]

theorem fixed_books_slack (s₀ s₁ a c η : ℝ) (ceiling : s₁ + η * a ≤ c) :
    s₁ - s₀ ≤ c - s₀ - η * a := by linarith

theorem lower_gap_with_error (s₀ s₁ measured₀ measured₁ ε : ℝ)
    (upper₀ : s₀ ≤ measured₀ + ε) (lower₁ : measured₁ - ε ≤ s₁) :
    measured₁ - measured₀ - 2 * ε ≤ s₁ - s₀ := by linarith

end OPH.SharedBoundary
