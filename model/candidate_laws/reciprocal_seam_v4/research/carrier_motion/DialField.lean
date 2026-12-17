import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Local comparisons for the stopped electric experiment. The incidence
matrix, the inverse tables, and the work calibration are separate inputs. -/
namespace ReciprocalSeamV4.DialField

/-- When a central launch and its three neighbours have the same mean,
the second comparison distinguishes a nonconstant triple. -/
theorem star (a b c d : ℝ) (h : d = (a+b+c)/3) :
    (a^2+b^2+c^2)/3-d^2 = ((a-b)^2+(b-c)^2+(c-a)^2)/9 := by
  subst d
  ring

/-- The mean and second moment of a common independent blank are enough. -/
theorem subtractBlank (mean square offset noise : ℝ) :
    (square + 2 * mean * offset + noise) - noise -
    2 * ((mean + offset) - offset) * offset = square := by
  ring

/-- In one singular direction k is the step times the singular value. -/
theorem step (x y k : ℝ) :
    let v := y-k*x
    let u := x+k*v
    u^2+v^2-k*u*v = x^2+y^2-k*x*y := by
  dsimp
  ring

/-- After withdrawal the difference energy is determined by the two
most recent local electric readings. The cross term uses the last kick. -/
theorem withdrawal (x prev total coupling : ℝ) (norm : total = 1)
    (kick : x - prev = coupling) :
    (total - 2*x + 1 + coupling)/2 = 1 - (x+prev)/2 := by
  linarith

/-- A fixed component with squared norm at least 1/2 and a freely
evolving component with correlation no lower than minus its squared norm. -/
theorem ceiling (fixed moving corr target : ℝ)
    (split : fixed + moving = 1) (project : 4 ≤ 8*fixed)
    (bound : -moving ≤ corr) (external : 1/12 < target) :
    (1 - (fixed + corr))/12 < target := by
  linarith

/-- The one-sided excess in work from reading the beginning of a step. -/
theorem timing (e f : ℝ) :
    e*(e-f) - (e^2-f^2)/2 = (e-f)^2/2 := by
  ring

/-- Reversing the illumination cancels the two fixed complex gains.
Here z is the product of the characteristic impedance and conductance. -/
theorem shunt {K : Type*} [Field K] (a b t u z : K)
    (ha : a ≠ 0) (hb : b ≠ 0) (ht : t ≠ 0) (hu : u ≠ 0) :
    (a * (-(z/2)*t) / (b*t)) * (b * (-(z/2)*u) / (a*u)) = (z/2)^2 := by
  field_simp

/-- The reciprocal product at a junction is quadratic in its total
shunt admittance. Unequal end admittances give a fixed offset. -/
theorem junction {K : Type*} [Field K] (l r t : K) :
    ((l-r-t)/(2*l))*((r-l-t)/(2*r)) =
      (t^2-(l-r)^2)/(4*l*r) := by
  rw [div_mul_div_comm]
  congr 1 <;> ring

/-- Switch the two branches independently. The fixed shunt and the
mismatch offset both drop out. -/
theorem switched {K : Type*} [Field K] (l r b g h : K) :
    let p := fun t : K => (t^2-(l-r)^2)/(4*l*r)
    (p (b+g+h)-p (b+g)) - (p (b+h)-p b) = (2*g*h)/(4*l*r) := by
  dsimp
  simp only [div_eq_mul_inv]
  ring

assert_no_sorry junction
assert_no_sorry switched
assert_no_sorry star
assert_no_sorry subtractBlank
assert_no_sorry step
assert_no_sorry withdrawal
assert_no_sorry ceiling
assert_no_sorry timing
assert_no_sorry shunt
end ReciprocalSeamV4.DialField
