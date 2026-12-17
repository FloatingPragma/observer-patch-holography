import Init

/-!
Scalar deductions for the two groups of paid pairs. The network hypotheses
and the construction of each bound from the price intervals are in PROOF.md.
-/
namespace ReciprocalSeam.Guide.Isolation
open Lean.Grind

section
variable {F : Type} [CommRing F]

/-- Four distinct terminals. The voltage contrast forgets all site prices. -/
theorem disjoint (a b c d u v x y : F) :
    (a+d+u) + (b+c+v) - (a+c+x) - (b+d+y) = u+v-x-y := by grind

/-- At one of three sinks the zero diagonal of the price table
removes the two site contributions for that terminal. -/
theorem sink (a x y z : F) :
    3*(x+a) - (0+(x+y)+(x+z)) = (3*a-x-y-z) + 2*x := by grind

/-- Compare two rows of the price table. Their diagonal Green entries
and loading constants cancel. Each column has a shared constant.
For a sink the separate correction in sink is needed. -/
theorem contrast (i j a x y z ia ix iy iz ja jx jy jz : F) :
    3*((i+a-2*ia)-(j+a-2*ja)) - ((i+x-2*ix)-(j+x-2*jx))
      - ((i+y-2*iy)-(j+y-2*jy)) - ((i+z-2*iz)-(j+z-2*jz)) =
    -2*((3*ia-ix-iy-iz)-(3*ja-jx-jy-jz)) := by grind

end

/-- Rational comparison after clearing denominators. For an outside
terminal the current towards the tested holder times its price
is bounded by the terminal degree times three voltage errors. -/
theorem outside (c price remainder degree error rise : Int)
    (hc : 0 ≤ c) (hr : 0 ≤ remainder)
    (high : price ≤ 3*rise)
    (balance : c*rise + remainder ≤ degree*error) :
    c*price ≤ 3*(degree*error) := by
  have h := Int.mul_le_mul_of_nonneg_left high hc
  have e : c*(3*rise) = 3*(c*rise) := by grind
  omega

/-- Sum all the outside inequalities, counting each terminal once. -/
theorem cut (edges : List (Int × Int)) (price : Int)
    (localBound : ∀ e ∈ edges, e.1*price ≤ e.2) :
    (edges.map Prod.fst).sum*price ≤ (edges.map Prod.snd).sum := by
  induction edges with
  | nil => simp
  | cons a xs ih =>
    have head := localBound a (by simp)
    have tail := ih (fun e he => localBound e (by simp [he]))
    simp only [List.map_cons, List.sum_cons, Int.add_mul]
    omega

/-- The measured resistance ceiling p gives the final price bound. -/
theorem isolate (degree price budget p unit : Int)
    (h : degree*price ≤ budget) (pays : unit ≤ degree*p)
    (hp : 0 ≤ p) (hm : 0 ≤ price) :
    unit*price ≤ budget*p := by
  have left := Int.mul_le_mul_of_nonneg_right pays hm
  have right := Int.mul_le_mul_of_nonneg_right h hp
  have eq : degree*p*price = degree*price*p := by grind
  omega

end ReciprocalSeam.Guide.Isolation
