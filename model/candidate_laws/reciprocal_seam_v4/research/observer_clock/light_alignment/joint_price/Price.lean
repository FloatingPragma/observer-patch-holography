import Init

/-!
Scalar identities used by the oscillator, supplier and turn estimates.
The spectral and preparation hypotheses are given in the experiment.
-/
namespace ReciprocalSeam.Guide.JointPrice
open Lean.Grind

section
variable {F : Type} [CommRing F]

/-- First and second moments of the spectral measure, with the
reference restricted to its bottom value and a lower bound on
all remaining prices. -/
theorem variance (average second low gap : F) :
    second - average^2 - (average-low)*(gap-average) =
    second - (low+gap)*average + low*gap := by grind

/-- Two active tip prices u and v. The displacement energy is
quadratic. After doubling all mixed terms the remaining price
is independent of the parked preparation a. -/
theorem mixed (u v a : F) :
    (a+u+v)^2 - (a+u)^2 - (a+v)^2 + a^2 = 2*u*v := by grind

/-- In a total-energy fibre, s is the funded squared norm of
the preparation, l the refusal amplitude and d = 1/(1+l). -/
theorem fibre (s l d : F) (norm : s+l*l = 1) (inverse : (1+l)*d = 1) :
    1-d*s-l = 0 ∧ 1-2*d+d*d*s = 0 := by
  have aux : s = (1-l)*(1+l) := by grind
  have hx : d*s = 1-l := by
    calc
      d*s = ((1+l)*d)*(1-l) := by grind
      _ = 1-l := by rw [inverse]; grind
  constructor <;> grind

/-- A dark sum of the two orders implies that the magnitude of
the contribution through the rest line (squared value on the
left) is bounded by the product of the two losses a,b. -/
theorem dark (a b : F) :
    (1-a)*(1-b) - a*b = 1-a-b := by grind

/-- An opposite scalar addition cancels even on the controlled
alternatives, including activation at different contacts. -/
theorem opposite (a b delta : F) : a+delta+(b-delta) = a+b := by grind

end

/-- If the sum port goes dark, the cost of the two tests together
is at least one gap. Integer units permit clearing denominators. -/
theorem turnCost (pa pb da db gap unit : Int) (positive : 0 ≤ gap)
    (dark : (unit-pa)*(unit-pb) ≤ pa*pb)
    (scale : 0 < unit)
    (a : gap*pa ≤ da*unit) (b : gap*pb ≤ db*unit) :
    gap ≤ da+db := by
  have h : unit*(unit-pa-pb) ≤ 0 := by grind
  have k : unit ≤ pa+pb := by
    by_cases hn : unit ≤ pa+pb
    · exact hn
    have prod := Int.mul_pos scale (show 0 < unit-pa-pb by omega)
    omega
  have j := Int.mul_le_mul_of_nonneg_left k positive
  have t : unit*(gap-da-db) ≤ 0 := by grind
  by_cases hn : gap ≤ da+db
  · exact hn
  have prod := Int.mul_pos scale (show 0 < gap-da-db by omega)
  omega

end ReciprocalSeam.Guide.JointPrice
