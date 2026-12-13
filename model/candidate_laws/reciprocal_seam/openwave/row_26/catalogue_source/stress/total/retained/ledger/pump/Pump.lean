import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar checks for the confined oscillator in the 15-owner enclosure.
The circuit columns and their support are checked in the exact replay. -/
namespace ReciprocalSeam.SharedFace
set_option autoImplicit false

/-- Put the entire mixed term on the seam. Its free change is the sum
of h E C (B+B') over incident faces, each paying the opposite amount. -/
theorem payment (e u b v h a c d z : ℝ)
    (electric : u - e = h*d) (magnetic : a*(v-b) = -h*z) :
    (u^2-h*u*d)-(e^2-h*e*c) = h*e*(c+d) ∧
    a*(v^2-b^2) = -h*z*(v+b) := by
  constructor
  · linear_combination (u + e) * electric
  · linear_combination (v + b) * magnetic

/-- On any eigencomponent k, two staggered electric echoes erase both
components. Use p=C B, kick, then p' = p - k E/3 and E' = E + p'/3. -/
theorem echoes (k a b : ℝ) :
    let e₀ := 9*a
    let p₁ := -k*e₀/3
    let e₁ := e₀ + p₁/3 + (k-18)*a + 9*b
    let p₂ := p₁ - k*e₁/3
    let e₂ := e₁ + p₂/3 + 9*a + (k-18)*b
    let p₃ := p₂ - k*e₂/3
    e₁ = -9*a+9*b ∧ e₂ = -9*b ∧ p₃ = 0 ∧ e₂+p₃/3+9*b = 0 := by
  dsimp
  exact ⟨by ring, by ring, by ring, by ring⟩

/-- After the transfer, x and y are the coefficients of the electric
and magnetic differences. No later booking is required. -/
noncomputable def work (x y : ℝ) : ℝ := ((y-x)^2+5*x^2)/18

theorem stored (x y : ℝ) :
    work (x+(y-2*x)/3) (y-2*x) = work x y := by
  unfold work
  ring

/-- Three independently read electric squares suffice. -/
theorem three_readings (x y : ℝ) :
    let u := x+(y-2*x)/3
    let v := u+((y-2*x)-2*u)/3
    work x y = (x^2+v^2)/4 + u^2/18 := by
  unfold work
  dsimp
  ring

/-- The recurrence fixes all quadratic records on the selected covariance. -/
theorem stationary (s t u : ℝ) (xy : t = s) (yy : u = 6*s) :
    (s+2*t+u)/9 = s ∧ (-2*s-t+u)/3 = t ∧ 4*s-4*t+u = u := by
  rw [xy, yy]
  exact ⟨by ring, by ring, by ring⟩

/-- No inference from retained work alone can identify the payer. -/
theorem funding (inside outside retained : ℝ)
    (balance : retained = inside + outside)
    (receipt : retained = 722) : inside = 0 ↔ outside = 722 := by
  constructor <;> intro h <;> linarith

assert_no_sorry payment
assert_no_sorry echoes
assert_no_sorry stored
assert_no_sorry three_readings
assert_no_sorry stationary
assert_no_sorry funding
end ReciprocalSeam.SharedFace
