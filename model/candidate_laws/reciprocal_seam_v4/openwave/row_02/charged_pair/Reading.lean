import Init

/-!
Algebra used by the charged-pair detector. The preparations, isolation,
clock matching and the extrapolation hypothesis are separate inputs.
-/
namespace ReciprocalSeam.ChargedPair
open Lean.Grind
variable {F : Type} [CommRing F]

/-- At the two launch phases the two sign differences give the real
    and imaginary parts of a times conjugate b. The probabilities each
    have denominator four. Other outcomes score zero. -/
theorem signs (x y u v : F) :
    ((x+u)^2 + (y+v)^2) - ((x-u)^2 + (y-v)^2) = 4*(x*u + y*v) ∧
    ((x-v)^2 + (y+u)^2) - ((x+v)^2 + (y-u)^2) = 4*(y*u - x*v) := by
  constructor <;> grind

/-- An equal unit phase multiplying both alternatives leaves both
    detector quadratures unchanged, for any pair of input amplitudes. -/
theorem common_phase (x y u v a b : F) (unit : a^2 + b^2 = 1) :
    let X := a*x-b*y
    let Y := b*x+a*y
    let U := a*u-b*v
    let V := b*u+a*v
    X*U + Y*V = x*u + y*v ∧ Y*U - X*V = y*u - x*v := by
  dsimp
  constructor <;> grind

/-- On a quadratic branch the two opposite launches recover four times
    the rest intercept even with an unknown linear drift. -/
theorem moving_intercept (e d a k : F) :
    let price := fun p => e+d*p+a*p^2
    let current := fun p => d+2*a*p
    2*(price k + price (-k)) - k*(current k-current (-k)) = 4*e := by
  dsimp
  grind

/-- Consequences of the square-root hypothesis at k and 2k.
    A and B stand for the squared ratios of kick to differential speed.
    The empirical test uses positive mass and speed on the short branch. -/
theorem two_currents (m invSpeedSq k A B : F)
    (first : A = m^2 + k^2*invSpeedSq)
    (second : B = m^2 + (2*k)^2*invSpeedSq) :
    4*A-B = 3*m^2 ∧ B-A = 3*k^2*invSpeedSq := by
  rw [first, second]
  constructor <;> grind

end ReciprocalSeam.ChargedPair
