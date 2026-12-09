import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.DustOpticsPacket

/-- Additive origins on the emitter and receiver cancel from their period comparison. -/
theorem independent_epochs (e₁ e₂ a₁ a₂ k l : ℝ) :
    ((e₂+k)-(e₁+k))/((a₂+l)-(a₁+l)) = (e₂-e₁)/(a₂-a₁) := by ring

/-- With the static spherical transfer rule supplied, the square of a
    frequency ratio between radii 2 and 4 determines the same mass length. -/
theorem two_radii {q μ : ℝ} (rate : q * (1 - μ/2) = 1 - μ) (regular : 2-q ≠ 0) :
    μ = 2 * (1-q)/(2-q) := by
  field_simp [regular]
  linarith

end OPH.DustOpticsPacket
