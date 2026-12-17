import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace V5Common.SkyStress

/-- Constant normal density, isotropic static balance and two equal
pressure readings at distinct lapses fix the integration constant. -/
theorem twoMeters {n m r p c : ℝ}
    (sep : n ≠ m) (left : n * (r + p) = c)
    (right : m * (r + p) = c) : p = -r ∧ c = 0 := by
  have h : (n - m) * (r + p) = 0 := by rw [sub_mul, left, right, sub_self]
  have hp := (mul_eq_zero.mp h).resolve_left (sub_ne_zero.mpr sep)
  exact ⟨by linarith, by rw [hp, mul_zero] at left; exact left.symm⟩

theorem allCells {n r p : ℝ} (hn : n ≠ 0)
    (ward : n * (r + p) = 0) : p = -r := by
  have := (mul_eq_zero.mp ward).resolve_left hn
  linarith

/-- For a transported adiabatic cell with fixed Killing volume, a
null work slope determines its radial pressure. -/
theorem work {n dn v dv r p : ℝ} (hv : v ≠ 0) (hd : dn ≠ 0)
    (cell : n * dv + v * dn = 0)
    (energy : r * v * dn - n * p * dv = 0) : p = -r := by
  have h : (v * dn) * (r + p) = 0 := by
    calc
      _ = (r * v * dn - n * p * dv) + p * (n * dv + v * dn) := by ring
      _ = 0 := by rw [cell, energy]; ring
  have := (mul_eq_zero.mp h).resolve_left (mul_ne_zero hv hd)
  linarith

/-- For zero current and isotropic stress the same contraction holds
for every unit timelike direction, including all ten grid probes. -/
theorem contraction {r p t x y z : ℝ} (hp : p = -r)
    (unit : t^2 - (x^2 + y^2 + z^2) = 1) :
    r * t^2 + p * (x^2 + y^2 + z^2) = r := by
  rw [hp]
  calc
    _ = r * (t^2 - (x^2 + y^2 + z^2)) := by ring
    _ = r := by rw [unit, mul_one]

/-- The two exchange turns (-z,x,-y), (-y,z,-x) fix no current
and no shear. Use just the indicated components of each symmetry. -/
theorem turns {x y z a b c xy xz yz : ℝ}
    (h₁ : x = -z) (h₂ : y = x) (h₃ : x = -y)
    (h₄ : a = c) (h₅ : b = a)
    (h₆ : xy = -xz) (h₇ : xz = yz) (h₈ : xz = xy) :
    x = 0 ∧ y = 0 ∧ z = 0 ∧ b = a ∧ c = a ∧ xy = 0 ∧ xz = 0 ∧ yz = 0 := by
  refine ⟨?_, ?_, ?_, h₅, h₄.symm, ?_, ?_, ?_⟩ <;> linarith

assert_no_sorry turns
assert_no_sorry twoMeters
assert_no_sorry allCells
assert_no_sorry work
assert_no_sorry contraction
#print axioms contraction

end V5Common.SkyStress
