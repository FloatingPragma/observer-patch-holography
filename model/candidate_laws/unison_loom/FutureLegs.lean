import Std

/-! Remaining conformal time after the second light leg.
The comparison uses no restriction on the nonnegative waits. -/
namespace Loom.FutureLegs
open Lean.Grind

variable {K : Type} [CommRing K] [LE K] [LT K] [Std.IsLinearOrder K]
    [Std.LawfulOrderLT K] [OrderedRing K]

/-- Subtract r for an outward light leg ending at u, then at least r
for the return ending at v. The two flight factors are a and b. -/
theorem flight (u v r a b : K) (ha : u*a = u+r)
    (hb : v*b = v+r) (wait : v+r ≤ u) (one : 1 ≤ a) :
    v*(a*b-1) ≤ 2*r := by
  have h := OrderedRing.mul_nonneg (show 0 ≤ u-(v+r) by grind)
    (show 0 ≤ a-1 by grind)
  have he : v*(a*b) = (v+r)*a := by rw [← hb]; grind
  grind

/-- Each future causal crossing costs at least r. Apply this inequality
backwards from a positive remaining interval at the final reception. -/
theorem earlier (x y r k : K) (leg : y+r ≤ x) (later : k*r < y) :
    (k+1)*r < x := by
  grind

/-- For a positive total flight e = exp(gF)-1. -/
theorem bound (r v k e : K) (hr : 0 < r) (he : 0 < e)
    (later : k*r < v) (trip : v*e ≤ 2*r) : k*e < 2 := by
  apply Classical.byContradiction
  intro h
  have h₁ := OrderedRing.mul_pos (show 0 < v-k*r by grind) he
  have h₂ := OrderedRing.mul_nonneg (show 0 ≤ k*e-2 by grind) (show 0 ≤ r by grind)
  grind

end Loom.FutureLegs
