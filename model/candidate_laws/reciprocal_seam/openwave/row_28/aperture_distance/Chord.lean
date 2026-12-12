import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Normalized chord identities. T denotes the timelike chord squared,
    s the squared spacing of two flashes and a,b squared half-angle sines. -/
namespace ApertureChord

theorem eliminate {s T a b u v P Q R S : ℝ}
    (send : s = 4 * P * R * a) (receive : s = 4 * Q * S * b)
    (first : T = 4 * u * P * Q) (second : T = 4 * v * R * S) :
    s^2 * (u * v) = T^2 * (a * b) := by
  calc
    _ = (4*P*R*a)*(4*Q*S*b)*(u*v) := by rw [← send, ← receive]; ring
    _ = (4*u*P*Q)*(4*v*R*S)*(a*b) := by ring
    _ = _ := by rw [← first, ← second]; ring

theorem range_ratio {p q r u v w a b c x y z : ℝ}
    (one : p*q*a = u*v*x) (two : p*r*b = u*w*y)
    (three : q*r*c = v*w*z) (pos : 0 < q*r) :
    p^2*(a*b*z) = u^2*(x*y*c) := by
  apply mul_left_cancel₀ pos.ne'
  calc
    _ = (p*q*a)*(p*r*b)*z := by ring
    _ = (u*v*x)*(u*w*y)*z := by rw [one,two]
    _ = u^2*(x*y)*(v*w*z) := by ring
    _ = _ := by rw [← three]; ring

/-- Compare two receivers of the same four emissions. -/
theorem angular {p q r s a b c d w x y z u v j l : ℝ}
    (h1 : p*q*a = w*x*u) (h2 : r*s*b = y*z*v)
    (h3 : p*r*c = w*y*j) (h4 : q*s*d = x*z*l)
    (pos : 0 < p*q*r*s) : (a*b)*(j*l) = (c*d)*(u*v) := by
  apply mul_left_cancel₀ pos.ne'
  calc
    _ = (p*q*a)*(r*s*b)*(j*l) := by ring
    _ = (w*x*u)*(y*z*v)*(j*l) := by rw [h1,h2]
    _ = (w*y*j)*(x*z*l)*(u*v) := by ring
    _ = _ := by rw [← h3,← h4]; ring

theorem scale {T C k : ℝ} (positive : 0 < T)
    (waist : C = 1 + k*T/4) : 12*(C-1)/T = 3*k := by
  rw [div_eq_iff positive.ne', waist]
  ring

/-- A common offset in relay angular distances cannot be inferred by
    taking ratios alone. A single known length fixes the scale. -/
theorem one_length {p q X T g : ℝ} (qpos : 0 < q)
    (quotient : g=p/q) (relay : T=4*X*p*q) :
    T = 4*X*q^2*g := by
  rw [quotient,relay]
  field_simp

assert_no_sorry eliminate
assert_no_sorry range_ratio
assert_no_sorry angular
assert_no_sorry scale
assert_no_sorry one_length
end ApertureChord
