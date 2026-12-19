import Std

/-! Finite algebra of the incoming-current comparison. The covariance,
state and clock arguments are in CURRENT_CLOCK.md. -/
namespace Spindle.CurrentClock
variable {F : Type} [Lean.Grind.CommRing F]

/-- Difference of two momenta in the free angular step. -/
theorem impulse (h k x p : F) :
    (p-h*k^2*x)-p = -(h*k^2*x) := by grind

/-- Two consecutive free coordinates obey the same second order recurrence
as the columns of the flight plane. -/
theorem step (h k x p : F) :
    let q := p-h*k^2*x
    let y := x+h*q
    y+h*(q-h*k^2*y) = (2-h^2*k^2)*y-x := by
  dsimp
  grind

/-- The area product in two whitened directions. -/
theorem gram (a b c d : F) :
    (a^2+c^2)*(b^2+d^2)-(a*b+c*d)^2 = (a*d-b*c)^2 := by grind

/-- In a two-mode purification v is the thermal multiplier, s the
magnitude of its negative cross term. -/
theorem squeeze (v s : F) (pure : v^2-s^2=1) :
    (v-s)*(v+s)=1 := by grind

/-- Uniform diagonal dominance ratio for off-diagonal row sum bounded by
117/40 and a diagonal of at least 49/8. -/
theorem ratio : 181 * (245-117) = 64 * (245+117) := by decide

/-- Rounded outwards on L2-6093. Even a correlated response at equal
units would need a commutator norm below the measured lower bound.
Use 9.051 for the covariance ceiling and 1.001 for the thermal factor. -/
theorem incompatible : 2 * 9051 * 1001 < 38 * 1000 * 1000 := by decide

end Spindle.CurrentClock
