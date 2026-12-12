import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! Finite two-leg radar reductions. A common de Sitter light cone, two
geodesics and instantaneous reflection are physical hypotheses. Coordinates
are a representation of those comparisons, never input readings. -/
namespace ReciprocalSeam.SkyRadar

/-- At a reflection let P and Q be the longitudinal components in the
centre's frame at the radar midpoint. The two light conditions force zero
longitudinal time component and the measured transverse norm.
x,y,z are spatial components and c,s the cosh and sinh of the half-time. -/
theorem two_legs (P Q x y z c s : ℝ) (hs : 0 < s)
    (unit : P^2 - Q^2 + x^2 + y^2 + z^2 = 1)
    (light₁ : P*c + Q*s = 1) (light₂ : P*c - Q*s = 1)
    (hyp : c^2 - s^2 = 1) :
    Q = 0 ∧ P*c = 1 ∧ (c*x)^2 + (c*y)^2 + (c*z)^2 = s^2 := by
  have h : Q*s = 0 := by linarith
  have hq := (mul_eq_zero.mp h).resolve_right hs.ne'
  have hp : P*c = 1 := by linarith
  refine ⟨hq, hp, ?_⟩
  rw [hq] at unit
  linear_combination c^2 * unit - (P*c+1) * hp + hyp

/-- On the timelike two-plane of the reflector each spatial component
is a fixed linear combination of the central spatial-axis coordinate
and time coordinate. The latter coordinates are C/c and S/c. -/
theorem plane (x t u c C S a b : ℝ)
    (relation : x = a*t + b*u) (ct : c*t = C) (cu : c*u = S) :
    c*x = a*C + b*S := by
  rw [relation]
  linear_combination a * ct + b * cu

/-- The identity needed on arbitrary, possibly unequal, midpoint gaps.
Take r = exp(h gap₁), w = exp(h gap₂), and middle time zero. -/
theorem interpolate (p q r w : ℝ) (hr : r ≠ 0) (hw : w ≠ 0) :
    (r*w - 1/(r*w))*(p+q) =
     (w - 1/w)*(p/r+q*r) + (r - 1/r)*(p*w+q/w) := by
  field_simp
  ring

/-- The squared reading in a single component, with no alignment assumption. -/
theorem square (p q r : ℝ) (hr : r ≠ 0) :
    (p*r + q/r)^2 = p^2*r^2 + 2*p*q + q^2/r^2 := by
  field_simp
  ring

/-- At successive equally spaced midpoints the squared norms have a
common constant plus growing and decaying terms. Here R = exp(2h gap).
The four-point test is independent of the three coefficients. -/
theorem four (a b d R : ℝ) (hr : R ≠ 0) :
    let u := fun (i : ℕ) => a*R^i+b/R^i+d
    (u 3-u 2) + (u 1-u 0) = (R+1/R)*(u 2-u 1) := by
  dsimp
  field_simp
  ring

/-- Once a rate passes the first four records the very same factor
predicts the next change. No division by the first contrast. -/
theorem fifth (a b d R : ℝ) (hr : R ≠ 0) :
    let u := fun (i : ℕ) => a*R^i+b/R^i+d
    u 4 = u 3 + (R+1/R)*(u 3-u 2) - (u 2-u 1) := by
  dsimp
  field_simp
  ring

/-- Flat space in its own proper units. Any constant velocity, including
a transverse one, gives a quadratic squared half-time. -/
theorem flat (a b d : ℝ) :
    let u := fun (t : ℝ) => a*t^2+b*t+d
    (u 3-u 2)+(u 1-u 0)=2*(u 2-u 1) := by
  dsimp
  ring

/-- The derivative at the left endpoint, divided by h, of the
interpolating solution is (z-y*C)/S. A positive margin is exactly the
condition that the inverse-sinh range cannot outrun the clock. -/
theorem slope (y z C S : ℝ) (h : C^2 - S^2 = 1)
    (gap : (C+y*z)^2 > (1+y^2)*(1+z^2)) :
    (z-y*C)^2 < S^2*(1+y^2) := by
  have e : S^2*(1+y^2)-(z-y*C)^2 =
      (C+y*z)^2-(1+y^2)*(1+z^2) := by
    linear_combination -(1+y^2) * h
  linarith

assert_no_sorry slope
assert_no_sorry two_legs
assert_no_sorry plane
assert_no_sorry interpolate
assert_no_sorry square
assert_no_sorry four
assert_no_sorry fifth
assert_no_sorry flat
end ReciprocalSeam.SkyRadar
