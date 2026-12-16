import Mathlib.Tactic.NoncommRing
import Mathlib.Util.AssertNoSorry

/-! Algebra of a linear field and its local square on a common invariant domain.
The hypotheses concern the commutator during the interval between probes. -/
namespace ReciprocalSeam.SquareTransfer

variable {R : Type*} [Ring R]
def bracket (x y : R) := x*y-y*x

/-- A central commutator suffices. No assumption about the incoming preparation. -/
theorem transfer (x y : R)
    (hx : x * bracket x y = bracket x y * x)
    (hy : y * bracket x y = bracket x y * y) :
    bracket (x*x) (y*y) = 2 * bracket x y * (x*y + y*x) := by
  have h : bracket x (y*y) = 2 * bracket x y * y := by
    calc
      _ = bracket x y * y + y * bracket x y := by unfold bracket; noncomm_ring
      _ = _ := by rw [hy, two_mul, add_mul]
  calc
    _ = x * bracket x (y*y) + bracket x (y*y) * x := by unfold bracket; noncomm_ring
    _ = _ := by
      rw [h, two_mul, add_mul, mul_add, ← mul_assoc x, hx, mul_add, add_mul]
      noncomm_ring

/-- A shift of the mean leaves the linear commutator unchanged. -/
theorem shifted (x y a b : R)
    (ax : a*y = y*a) (bx : b*x = x*b) (ab : a*b = b*a) :
    bracket (x+a) (y+b) = bracket x y := by
  unfold bracket
  simp only [add_mul, mul_add, ax, bx, ab]
  noncomm_ring

assert_no_sorry transfer
assert_no_sorry shifted
end ReciprocalSeam.SquareTransfer
