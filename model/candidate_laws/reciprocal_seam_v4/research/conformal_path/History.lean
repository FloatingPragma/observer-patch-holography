import Mathlib.Data.Complex.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite comparisons for the one-seam experiments.
The complex numbers in the polarization lemma are matrix entries of
Dρ and ρD†. No commutation between D and ρ is assumed. -/
namespace ReciprocalSeamV4.History
open Complex

/-- Recombining differences of the two binary settings selects one
side of the operator product, even with a spectator. -/
theorem polarization (left right : ℂ) :
    let x := (left + right) / 2
    let y := (I * left - I * right) / 2
    x - I*y = left ∧ x + I*y = right := by
  dsimp
  constructor
  · ring_nf
    rw [I_sq]
    ring
  · ring_nf
    rw [I_sq]
    ring

/-- One oscillator and an arbitrary static phase. c is its
cosine, and y is the value of the weighted exponential at n. -/
theorem second_difference (h w c n g y previous next offset : ℂ)
    (angle : 2*c = 2 - h^2*w)
    (recurrence : previous + next = 2*c*y) :
    (next - offset + (n+1)*g) + (previous - offset + (n-1)*g) -
      2*(y - offset + n*g) = -h^2*w*y := by
  calc
    _ = (previous + next) - 2*y := by ring
    _ = _ := by rw [recurrence, angle]; ring

/-- Shared incident readings with the third set by zero divergence.
Symmetry of the mixed term at a fixed lag is a hypothesis. -/
theorem third_reading (x y xy yx : ℂ) (swap : xy = yx) :
    ((x + y + xy + yx) - x - y)/2 = xy := by
  rw [swap]
  ring

/-- c^2 = 3/2 and v^2 = 3/4 for a regular patch. This is the
coefficient of the filtered k³ measure with r = √3. -/
theorem power_normalization (r : ℝ) (hr : r^2 = 3) :
    8*(3/2:ℝ)^2 = 3*(r/2)*(4*r) := by
  calc
    _ = 6*3 := by ring
    _ = 6*r^2 := by rw [hr]
    _ = _ := by ring

assert_no_sorry polarization
assert_no_sorry second_difference
assert_no_sorry third_reading
assert_no_sorry power_normalization
end ReciprocalSeamV4.History

