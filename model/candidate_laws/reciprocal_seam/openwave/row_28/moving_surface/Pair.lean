import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# Two independent shape-preserving motions

The geometric and measurement hypotheses are in PAIR.md. These checks cover
two-site independence, the component eliminations, propagation on a smooth
path (including zeros of the Killing field), and the area conversion.
-/

namespace ReciprocalSeam.MovingSurface.Pair

theorem independent {a b c d u v : ℝ}
    (rank : a*d-b*c ≠ 0) (one : a*u+b*v = 0) (two : c*u+d*v = 0) :
    u = 0 ∧ v = 0 := by
  have p : (a*d-b*c)*u = 0 := by linear_combination d*one - b*two
  have q : (a*d-b*c)*v = 0 := by linear_combination a*two - c*one
  exact ⟨(mul_eq_zero.mp p).resolve_left rank, (mul_eq_zero.mp q).resolve_left rank⟩

/-- In the frame with X=q e₂, the two weighted commutators fix M₁₁
and M₁₂. Here u,v are radial derivatives, s,t angular derivatives. -/
theorem component {f g u v s t A B D : ℝ}
    (normal : f*v-g*u = 0) (along : f*t-g*s ≠ 0)
    (first : f*D-u*A+s*B = 0) (second : g*D-v*A+t*B = 0) :
    B = 0 := by
  have h : (f*t-g*s)*B = 0 := by
    linear_combination f*second - g*first + A*normal
  exact (mul_eq_zero.mp h).resolve_left along

theorem alignment {f g u v s t θ : ℝ}
    (normal : f*v-g*u = 0) (along : f*t-g*s ≠ 0)
    (rotation : u*t-v*s = θ*(f*t-g*s)) :
    u = θ*f ∧ v = θ*g := by
  have p : (f*t-g*s)*(u-θ*f) = 0 := by
    linear_combination f*rotation + s*normal
  have q : (f*t-g*s)*(v-θ*g) = 0 := by
    linear_combination g*rotation + t*normal
  exact ⟨sub_eq_zero.mp ((mul_eq_zero.mp p).resolve_left along),
         sub_eq_zero.mp ((mul_eq_zero.mp q).resolve_left along)⟩

/-- Use either nonvanishing motion h. L is M₂₂. -/
theorem curvature_rate {K L Λ θ h dK dL : ℝ} (nonzero : h ≠ 0)
    (constraint : 2*K+L = Λ) (rate : 2*dK+dL = 0)
    (commute : h*((K-L)*θ-dL) = θ*h*(L-K)) :
    dK = θ*(Λ-3*K) := by
  have eq : h*(dK-θ*(Λ-3*K)) = 0 := by
    linear_combination commute/2 + h*rate/2 + θ*h*constraint
  exact sub_eq_zero.mp ((mul_eq_zero.mp eq).resolve_left nonzero)

/-- D = Λ−3K and Q = |X|². A mean-value point for D² Q³ on a
unit parameter interval supplies the secant. The regular-frame equations
are needed only where Q is nonzero. -/
theorem path {D Q dD dQ : ℝ → ℝ}
    (rates : ∀ t : ℝ, 0 < t → t < 1 → Q t ≠ 0 →
      ∃ ψ : ℝ, dD t = -3*ψ*D t ∧ dQ t = 2*ψ*Q t)
    (secant : ∃ t : ℝ, 0 < t ∧ t < 1 ∧
      (D 1)^2*(Q 1)^3 - (D 0)^2*(Q 0)^3 =
        2*D t*dD t*(Q t)^3 + 3*(D t)^2*(Q t)^2*dQ t)
    (pole : Q 0 = 0) (regular : Q 1 ≠ 0) : D 1 = 0 := by
  obtain ⟨t, lo, hi, eq⟩ := secant
  have rate : 2*D t*dD t*(Q t)^3 + 3*(D t)^2*(Q t)^2*dQ t = 0 := by
    by_cases z : Q t = 0
    · rw [z]
      ring
    obtain ⟨ψ, d, q⟩ := rates t lo hi z
    rw [d, q]
    ring
  rw [rate, pole] at eq
  have h : (D 1)^2*(Q 1)^3 = 0 := by linear_combination eq
  exact (pow_eq_zero_iff (by decide : (2:ℕ) ≠ 0)).mp
    ((mul_eq_zero.mp h).resolve_right (pow_ne_zero 3 regular))

theorem area {K Λ A π : ℝ} (pointwise : Λ-3*K = 0)
    (sphere : K*A = 4*π) : Λ*A = 12*π := by
  linear_combination A*pointwise + 3*sphere

/-- A single nonzero constant field on the product sphere passes the
shape equation. Its two equal normal sectional curvatures vanish. -/
theorem product_control {K Λ A π : ℝ} (constraint : K+0+0 = Λ)
    (sphere : K*A = 4*π) (positive : 0 < π) : Λ*A ≠ 12*π := by
  rw [← constraint, add_zero, add_zero, sphere]
  linarith

/-- Polar cross-check. On a regular radial sector a is the signed
angular Jacobi length, v = a′, w = a″, L the angular component of M. -/
theorem polar_integral {a v w K L Λ : ℝ} (jacobi : w = -K*a)
    (angular : L*a^2 = 1-v^2) (constraint : 2*K+L = Λ) :
    v*(1-v^2-2*a*w-Λ*a^2) = 0 := by
  linear_combination -2*a*v*jacobi - v*angular + v*a^2*constraint

theorem polar_target {a v K L Λ : ℝ} (regular : a ≠ 0)
    (angular : L*a^2 = 1-v^2) (constraint : 2*K+L = Λ)
    (pole_integral : a*(1-v^2-Λ*a^2/3) = 0) : Λ = 3*K := by
  have eq : a^3*(Λ-3*K) = 0 := by
    linear_combination (3/2)*a*angular - (3/2)*a^3*constraint + (3/2)*pole_integral
  exact sub_eq_zero.mp ((mul_eq_zero.mp eq).resolve_left (pow_ne_zero 3 regular))

assert_no_sorry polar_integral
assert_no_sorry polar_target
assert_no_sorry independent
assert_no_sorry component
assert_no_sorry alignment
assert_no_sorry curvature_rate
assert_no_sorry path
assert_no_sorry area
assert_no_sorry product_control

end ReciprocalSeam.MovingSurface.Pair
