import Std

/-! Finite algebra for the local Loom hand at seal and a two-leg return.
The phase probabilities, transport, timing and spatial placement
are inputs to these implications. -/
namespace Loom.SealClock

/-- In turns let b be the rate less 1/12. Matching both bases at
22 gives 22b=k. The odd basis at 23 gives 23b=n or n-10/3.
On the first branch this leaves only k=0. -/
theorem firstTurn (k n : Int) (lo : -22 ≤ 12*k) (hi : 12*k ≤ 242)
    (odd : 23*k = 22*n ∨ 69*k = 66*n - 220) : k = 0 := by
  omega

/-- Differences between the three unwrapped exposure phases recover
both increments modulo turns. Here one turn has size one. -/
theorem exposures {K : Type} [Lean.Grind.CommRing K]
    (a d x y z u v : K)
    (one : a*x+d*y = z) (two : (a+1)*x+d*y = u)
    (three : a*x+(d+1)*y = v) : x = u-z ∧ y = v-z := by
  constructor <;> grind

/-- One additional turn per period, with moving fraction 1/13,
restores the nominal turn for the moving leg. -/
theorem extra : 13 * 1 = 1 + 12 ∧ 169 * 800^2 < 168 * 845^2 := by decide

open Lean.Grind
variable {K : Type} [CommRing K] [LE K] [LT K] [Std.IsLinearOrder K]
    [Std.LawfulOrderLT K] [OrderedRing K]

/-- At least one leg fits within a single period of the source.
The intermediate home has no prescribed offset. -/
theorem short (a b : K) (total : a+b = 2) : a ≤ 1 ∨ b ≤ 1 := by grind

/-- An elapsed-time upper bound from any positive lower bound r
on comoving separation times the minimum scale factor. -/
theorem loss (u a r : K) (pos : 0 ≤ a) (limit : a ≤ 1)
    (moving : u*u+r*r ≤ a*a) : u*u ≤ 1-r*r := by
  have := OrderedRing.mul_nonneg (show 0 ≤ 1-a by grind) (show 0 ≤ 1+a by grind)
  grind

/-- A strictly monotone analyser with slope at least m separates
the target phase t from every phase no greater than the cap c. -/
theorem gap (m t c x e : K) (hm : 0 < m) (cap : x ≤ c) (small : c < t)
    (slope : m*(t-x) ≤ e) : 0 < e ∧ m*(t-c) ≤ e := by
  have := OrderedRing.mul_pos hm (show 0 < t-c by grind)
  have := OrderedRing.mul_nonneg (show 0 ≤ m by grind) (show 0 ≤ c-x by grind)
  grind

end Loom.SealClock
