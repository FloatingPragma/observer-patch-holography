import Std

/-! Timing comparisons for two independent receivers. The local interval
bounds, persistent paths and metric inequalities are hypotheses. -/
namespace Spindle.Repeated
open Lean.Grind
variable {K : Type} [CommRing K]

/-- A common transmission interval cancels both unknown path lengths. -/
theorem cancel (a b x y u v p q : K)
    (x₁ : x = a+p) (x₂ : y = b+p) (y₁ : u = a+q) (y₂ : v = b+q) :
    y-x = v-u := by grind

variable [LE K] [LT K] [Std.IsLinearOrder K] [Std.LawfulOrderLT K] [OrderedRing K]

/-- In a static chart the longer repeat bounds the two periods' ratio. -/
theorem relativePeriod (x y g w p q : K) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hx : g-w ≤ x) (hy : y ≤ g+w) (eq : p*x = q*y) :
    p*(g-w) ≤ q*(g+w) := by
  have := OrderedRing.mul_le_mul_of_nonneg_left hx hp
  have := OrderedRing.mul_le_mul_of_nonneg_left hy hq
  grind

/-- Opposite arrival leads. The distances may have any common static centre.
One of the two stations must be at least half its lead from that centre. -/
theorem apart (a b ax bx ay' by' dx dy d l r : K)
    (left : l ≤ (b+bx)-(a+ax)) (right : r ≤ (a+ay')-(b+by'))
    (pathA : ay' ≤ ax+d) (pathB : bx ≤ by'+d) (via : d ≤ dx+dy) :
    l+r ≤ 2*d ∧ (l ≤ 2*dx ∨ r ≤ 2*dy) := by grind

/-- Compare the two conformal intervals in logs. x and y are log
ratios of the same emission intervals. Each receiver gives a lower
bound in its own direction, with the indicated local uncertainty. -/
theorem opposite (x y first last lowA highA lowB highB : K)
    (shared : x = y) (a : lowA-highB+first ≤ x)
    (b : lowB-highA+last ≤ -y) :
    first+last ≤ highA-lowA+(highB-lowB) := by grind

/-- Linear interpolation between two ordered pairs preserves the margin. -/
theorem interpolate (a b x y m t : K) (ht : 0 ≤ t) (ht' : t ≤ 1)
    (early : a+m ≤ b) (late : x+m ≤ y) :
    (1-t)*a+t*x+m ≤ (1-t)*b+t*y := by
  have h : 0 ≤ 1-t := by grind
  have := OrderedRing.mul_le_mul_of_nonneg_left early h
  have := OrderedRing.mul_le_mul_of_nonneg_left late ht
  grind

end Spindle.Repeated
