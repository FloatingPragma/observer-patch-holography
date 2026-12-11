import Mathlib.Tactic

namespace ReciprocalSeam.ChargedFormation

/-- Both sides of the formation keep two weak constituents on the apparatus. -/
theorem common_charge_reference (p e μ : ℝ) :
    (p+2*μ)-(e+2*μ) = p-e := by ring

/-- On the registered track the moving double has the same odd and electric
    terms as the lower, with 48 extra contrast units. The free upper costs 16. -/
theorem formation_from_breakup (lower daughter : ℝ) :
    (lower+48)-daughter = 32+((lower+16)-daughter) := by ring

/-- A common upper reference reverses the normalized middle spacing. -/
theorem released_spacing (p a b c : ℝ) (hac : a < c) :
    ((p-b)-(p-c))/((p-a)-(p-c)) = 1-(b-a)/(c-a) := by
  have h : c-a ≠ 0 := ne_of_gt (sub_pos.mpr hac)
  have hp : (p-a)-(p-c) = c-a := by ring
  rw [hp]
  field_simp
  ring

theorem release_in_bounds (p e pmin pmax emin emax : ℝ)
    (hp₀ : pmin ≤ p) (hp₁ : p ≤ pmax) (he₀ : emin ≤ e) (he₁ : e ≤ emax) :
    pmin-emax ≤ p-e ∧ p-e ≤ pmax-emin := by constructor <;> linarith

end ReciprocalSeam.ChargedFormation
