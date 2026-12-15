import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite algebra for sky_volume.py. P stands for π. V is the normalized
response of volume inside a fixed areal rim (physical slope 4 P b V).
A is the area slope at fixed proper volume. W is the entropy slope and
C the scalar boundary contribution to subtract. The common geometry,
its first variation and the aperture identity are independent inputs. -/

namespace ReciprocalSeam.SkyVolume

variable {P b q r η A V W C : ℝ}

theorem residual (aperture : W - C = 2*P*q*V/r)
    (geometry : A = -8*P*b*q*V/r) :
    η*A + W - C = (1 - 4*η*b)*(2*P*q*V/r) := by
  rw [add_sub_assoc, aperture, geometry]
  ring

theorem stationary (aperture : W - C = 2*P*q*V/r)
    (geometry : A = -8*P*b*q*V/r) (gain : 4*η*b = 1) :
    η*A + W - C = 0 := by
  rw [residual aperture geometry, gain, sub_self, zero_mul]

/-- A zero volume signal leaves the gain untested. -/
theorem stationary_iff (hP : 0 < P) (hq : 0 < q) (hr : 0 < r) (hV : V ≠ 0)
    (aperture : W - C = 2*P*q*V/r) (geometry : A = -8*P*b*q*V/r) :
    η*A + W - C = 0 ↔ 4*η*b = 1 := by
  have hn : 2*P*q*V/r ≠ 0 := div_ne_zero (mul_ne_zero (by positivity) hV) hr.ne'
  rw [residual aperture geometry, mul_eq_zero, or_iff_left hn, sub_eq_zero, eq_comm]

variable {V₁ V₂ E K y₁ y₂ ε₁ ε₂ : ℝ}

/-- The same interior subtraction K must apply at both enclosing rims. -/
theorem two_rims (hy : y₂ ≠ y₁)
    (first : V₁ = E*y₁ - K) (second : V₂ = E*y₂ - K) :
    (V₂ - V₁)/(y₂ - y₁) = E := by
  apply (div_eq_iff (sub_ne_zero.mpr hy)).mpr
  rw [first, second]
  ring

theorem rim_error (hy : y₂ ≠ y₁)
    (first : |V₁ - (E*y₁ - K)| ≤ ε₁) (second : |V₂ - (E*y₂ - K)| ≤ ε₂) :
    |(V₂ - V₁)/(y₂ - y₁) - E| ≤ (ε₁ + ε₂)/|y₂ - y₁| := by
  have change : (V₂ - V₁)/(y₂ - y₁) - E =
      ((V₂ - (E*y₂ - K)) - (V₁ - (E*y₁ - K)))/(y₂ - y₁) := by
    apply sub_eq_iff_eq_add.mpr
    rw [div_eq_iff (sub_ne_zero.mpr hy), add_mul, div_mul_cancel₀ _ (sub_ne_zero.mpr hy)]
    ring
  rw [change, abs_div]
  apply div_le_div_of_nonneg_right _ (abs_nonneg _)
  obtain ⟨h₁, h₂⟩ := abs_le.mp first
  obtain ⟨h₃, h₄⟩ := abs_le.mp second
  exact abs_le.mpr ⟨by linarith, by linarith⟩

assert_no_sorry residual
assert_no_sorry stationary
assert_no_sorry stationary_iff
assert_no_sorry two_rims
assert_no_sorry rim_error

end ReciprocalSeam.SkyVolume
