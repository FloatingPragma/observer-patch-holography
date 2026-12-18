import Std

/-! Opposite detector sums in two questions, with arbitrary additive offsets.
Only four late readings need upper bounds. See DELAY_HORIZON.md. -/
namespace Loom.DelayHorizon
open Lean.Grind

variable {K : Type} [CommRing K] [LE K] [LT K] [Std.IsLinearOrder K]
    [Std.LawfulOrderLT K] [OrderedRing K]

/-- At the first question detector i is early and both j,k are late.
At the second question i and its mate m are late. The other three
measurements need only have nonnegative distance to the clock limit. -/
theorem four_late (ci cm cj ck i m j k i' m' j' k' L : K)
    (first : (ci-i)+(cm-m) = (cj-j)+(ck-k))
    (second : (ci-i')+(cm-m') = (cj-j')+(ck-k'))
    (hm : 0 ≤ m) (hj : 0 ≤ j') (hk : 0 ≤ k')
    (late1 : j ≤ L) (late2 : k ≤ L) (late3 : i' ≤ L) (late4 : m' ≤ L) :
    i ≤ 4*L := by
  grind

/-- Select a detector attaining the maximum early scale. If all late
scales are bounded by a fraction of that maximum, the fraction is at
least one quarter. -/
theorem ratio (early late fraction : K) (pos : 0 < early)
    (comparison : early ≤ 4*late)
    (contraction : late ≤ fraction*early) : 1 ≤ 4*fraction := by
  apply Classical.byContradiction
  intro h
  have hp : 0 < 1-4*fraction := by grind
  have := OrderedRing.mul_pos hp pos
  grind

end Loom.DelayHorizon
