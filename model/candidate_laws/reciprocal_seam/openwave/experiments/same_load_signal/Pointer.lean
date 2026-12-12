import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Algebra of the pointer comparison. The joint sharp observables,
    calibration of the two-level codes and electric histories are assumptions. -/
namespace ReciprocalSeam.SameLoad

/-- Opposite sender words have opposite signs in each nonblank channel.
Weighting the channels by the terminal sign restores all cross terms. -/
theorem erasure (d c : ℝ) :
    (d+c)/2 + (d-c)/4 + (d-c)/4 = d ∧
    (d+c)/2 - (d-c)/4 - (d-c)/4 = c := by
  constructor <;> ring

/-- For two commuting signs the ++ weight is fixed by three contrasts.
Using only the first two loses precisely the -- weight. -/
theorem two_and_three (a b c d : ℝ) (total : a+b+c+d = 1) (hd : 0 ≤ d) :
    let x := a+b-c-d
    let y := a-b+c-d
    let z := a-b-c+d
    (1+x+y+z)/4 = a ∧ (x+y)/2 ≤ a := by
  dsimp
  constructor <;> linarith

/-- A product input with local Bloch vectors in the unit balls.
The axes absorb signed permutations of both coordinate systems. -/
theorem product_bound (a b c u v w : ℝ)
    (hr : a^2+b^2+c^2 ≤ 1) (hb : u^2+v^2+w^2 ≤ 1) :
    (1+a*u+b*v+c*w)/4 ≤ 1/2 := by
  nlinarith [sq_nonneg (a-u), sq_nonneg (b-v), sq_nonneg (c-w)]

end ReciprocalSeam.SameLoad
