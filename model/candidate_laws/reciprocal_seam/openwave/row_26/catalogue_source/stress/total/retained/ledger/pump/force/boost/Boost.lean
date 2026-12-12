import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Rest-frame energy flux tests. x is any one position component.
The identification of measured current with c^2 times physical
momentum is a hypothesis on moving observers. -/
namespace ReciprocalSeam.EnergyDipole
set_option autoImplicit false

/-- One seam, oriented out of the first face. v and w are the
two later magnetic readings. t interpolates the mixed prices. -/
theorem share (e f a b v w h t : ℝ) (step : f-e=h*(v-w)) :
    -h*v*(e+f)+(f^2-e^2)/2+t*h*(f*(v+w)-e*(a+b))/2 =
    -h*((1-t)*(v+w)*(e+f)+t*e*(a+b+v+w))/2 := by
  linear_combination ((f+e)/2)*step

theorem inertial (a b c p q h : ℝ) (h₀ : b-a=h*p) (h₁ : c-b=h*q)
    (conserved : p=q) : c-2*b+a=0 := by
  rw [conserved] at h₀
  linarith

/-- The rear chamber and the middle are stationary only when their
positions equal the shared face, here taken as origin. -/
theorem collapse (l r m t : ℝ) (ht : 0 ≤ t)
    (h₁ : 3*(l+r)-m = 0)
    (h₂ : (17*t+10)*(l+r)+(187*t+299)*m=0)
    (h₃ : 5*(389*t+574)*l-(503*t+802)*r+5*(607*t+959)*m=0) :
    l=0 ∧ r=0 ∧ m=0 := by
  have hs : (578*t+907)*(l+r) = 0 := by
    linear_combination (187*t+299)*h₁ + h₂
  have sum : l+r = 0 :=
    (mul_eq_zero.mp hs).resolve_left (by linarith)
  have hm : m=0 := by linarith
  rw [hm] at h₃
  have hp : (2448*t+3672)*l = 0 := by
    linear_combination h₃ + (503*t+802)*sum
  have hl : l=0 := (mul_eq_zero.mp hp).resolve_left (by linarith)
  exact ⟨hl, by linarith, hm⟩

/-- For a quadratic moment, two opposite increments to the same launch. -/
theorem held (a b c x y : ℝ) :
    a*(x+y)^2+b*(x+y)+c + (a*(x-y)^2+b*(x-y)+c) =
    2*(a*x^2+b*x+c)+2*a*y^2 := by ring

/-- A triangular time average, or an exact staggered finite Ward law. -/
theorem pressure (a b c p q h s : ℝ)
    (h₀ : b-a=2*h*p) (h₁ : c-b=2*h*q)
    (ward : q-p=h*s) : c-2*b+a=2*h^2*s := by
  linear_combination h₁ - h₀ + 2*h*ward

assert_no_sorry share
assert_no_sorry inertial
assert_no_sorry collapse
assert_no_sorry held
assert_no_sorry pressure
end ReciprocalSeam.EnergyDipole

namespace ReciprocalSeam.EnergyDipole
/-- Projection of a symmetric current on a second time axis, on the same
cut. The two balance residuals bound the reconstructed momentum residual. -/
theorem projected_balance (g s a b j p q f x y k : ℝ)
    (before : x=g*a-s*p) (after : y=g*b-s*q) (flow : k=g*j-s*f) :
    s*(q-p+f)=g*(b-a+j)-(y-x+k) := by
  rw [before,after,flow]
  ring

assert_no_sorry projected_balance
end ReciprocalSeam.EnergyDipole
