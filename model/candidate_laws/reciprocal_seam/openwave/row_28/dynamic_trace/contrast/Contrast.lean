import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
A released shell in a spherical vacuum exterior. This file checks the
scalar implication. At each initial radius, y(0) = 1, y'(0) = 0, and
the radial geodesic equation is y² y'' = K y³ − m. K = Λ/3 and m is the
mass length divided by the cube of the initial radius. Derivatives are
on a calibrated proper clock in light-distance units. The hypotheses
below concern values and derivatives at release, not an assertion of
the metric or a physical identification of the measured shell.
-/
namespace ReciprocalSeam.DynamicTrace.Contrast
set_option autoImplicit false

noncomputable section

def A (K m : ℝ) : ℝ := K - m
def F (K m : ℝ) : ℝ := (K + 2*m) * A K m

/-- The value and second derivative of the radial equation at rest. -/
theorem atRest (K m a f : ℝ) (zero : a = K-m)
    (second : f + 2*a^2 = 3*K*a) : a = A K m ∧ f = F K m := by
  unfold F A
  rw [zero] at second ⊢
  constructor
  · rfl
  · linarith

/-- The chain rule for z = y^p at y = 1, y' = 0 gives these two
polynomials for the second and fourth derivatives respectively. -/
def Z₂ (p K m : ℝ) : ℝ := p * A K m
def Z₄ (p K m : ℝ) : ℝ := p * (F K m + 3*(p-1)*(A K m)^2)

/-- The power 5/3 of radius is the power 5/6 of normalized area.
Even one absolute release obeys this identity, including a static one. -/
theorem absolute (K m : ℝ) :
    Z₄ (5/3) K m = 3*K * Z₂ (5/3) K m := by
  unfold Z₄ Z₂ F A
  ring

/-- One uncompensated reading suffices away from force balance. -/
theorem single {K m : ℝ} (h : K ≠ m) :
    Z₄ (5/3) K m / Z₂ (5/3) K m = 3*K := by
  have nz : Z₂ (5/3) K m ≠ 0 := by
    unfold Z₂ A
    exact mul_ne_zero (by norm_num) (sub_ne_zero.mpr h)
  exact (div_eq_iff nz).mpr (absolute K m)

/-- Only the differences of the two transformed derivatives enter.
The power is applied per preparation, before subtraction. -/
def ratio (p K m₀ m₁ : ℝ) : ℝ :=
  (Z₄ p K m₁ - Z₄ p K m₀)/(Z₂ p K m₁ - Z₂ p K m₀)

theorem nonzero {p K m₀ m₁ : ℝ} (hp : p ≠ 0) (h : m₁ ≠ m₀) :
    Z₂ p K m₁ - Z₂ p K m₀ ≠ 0 := by
  unfold Z₂ A
  rw [← mul_sub]
  exact mul_ne_zero hp (by intro e; apply h; linarith)

theorem contrast {K m₀ m₁ : ℝ} (h : m₁ ≠ m₀) :
    ratio (5/3) K m₀ m₁ = 3*K := by
  unfold ratio
  apply (div_eq_iff (nonzero (by norm_num) h)).mpr
  rw [absolute, absolute, mul_sub]

theorem generalPower {p K m₀ m₁ : ℝ} (hp : p ≠ 0) (h : m₁ ≠ m₀) :
    ratio p K m₀ m₁ = (6*p-7)*K + (5-3*p)*(m₀+m₁) := by
  unfold ratio
  apply (div_eq_iff (nonzero hp h)).mpr
  unfold Z₄ Z₂ F A
  ring

/-- Equality for just two contrasts of distinct mass sums forces 5/3.
A constant transform (p = 0) has no nonzero denominator. -/
theorem uniquePower {p K u v x y : ℝ} (hp : p ≠ 0)
    (uv : v ≠ u) (xy : y ≠ x) (sums : u+v ≠ x+y)
    (agree : ratio p K u v = ratio p K x y) : p = 5/3 := by
  rw [generalPower hp uv, generalPower hp xy] at agree
  have z : (5-3*p)*(u+v-(x+y)) = 0 := by linarith
  have := (mul_eq_zero.mp z).resolve_right (sub_ne_zero.mpr sums)
  linarith

private theorem outer {q m₀ m₁ : ℝ} (hq : 1 < q) (h : m₁ ≠ m₀) :
    m₁/q ≠ m₀/q := by
  intro eq
  have nz : q ≠ 0 := by linarith
  field_simp at eq
  exact h eq

/-- The original radius instrument uses g = −ratio 1. For untransformed
area use g = −ratio 2. Both contrasts scale the masses by 1/q at
the outer shell with known q = (b/a)³. -/
theorem twoShells {p K m₀ m₁ q : ℝ} (hp : p ≠ 0) (hq : 1 < q) (h : m₁ ≠ m₀) :
    (q * (-ratio p K (m₀/q) (m₁/q)) - (-ratio p K m₀ m₁))/(q-1) = (7-6*p)*K := by
  rw [generalPower hp (outer hq h), generalPower hp h]
  apply (div_eq_iff (sub_pos.mpr hq).ne').mpr
  have nz : q ≠ 0 := by linarith
  field_simp
  ring

assert_no_sorry atRest
assert_no_sorry absolute
assert_no_sorry single
assert_no_sorry nonzero
assert_no_sorry contrast
assert_no_sorry generalPower
assert_no_sorry uniquePower
assert_no_sorry twoShells
end
end ReciprocalSeam.DynamicTrace.Contrast
