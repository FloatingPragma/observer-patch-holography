import Std

/-! A relay responds to a random choice only when the incoming total is odd.
The meter comparisons use one of four assignments with equal probability.
All scores for the four assignments use one fixed detector direction. -/
namespace Spindle.Relay

/-- Only one incoming total can enable the relay. -/
theorem one_odd (n : Nat) :
    (n % 2 = 1 ∧ (n+1) % 2 = 0) ∨ (n % 2 = 0 ∧ (n+1) % 2 = 1) := by omega

open Lean.Grind
variable {F : Type} [CommRing F]

/-- Divide the four signals by the same noise scale and project on D.
Let r be the blank forecast, s the active midpoint and h half the
projected half-difference. The signed scores cancel under additivity
even if all three forecast quantities are wrong. -/
theorem signed_sum (a b c d r s h : F) (null : a+d = b+c) :
    ((a-r)+h) + (-(b-r)+h) + (-(c-s)-h) + ((d-s)-h) = 0 := by grind

/-- On the predicted table the same four signed scores are positive
when the detector has nonzero response. -/
theorem predicted (r s h : F) :
    ((r-r)+h) = h ∧ (-(r-r)+h) = h ∧
    (-((s-2*h)-s)-h) = h ∧ ((s+2*h)-s-h) = h := by grind

/-- Each adjacent pair contributes this determinant to the time-order
score. Both times undergo the same rotation, chosen separately for
each series. Subtraction of the series means commutes with it. -/
theorem time_order (u v w z c s : F) (unit : c*c+s*s = 1) :
    (c*u-s*w)*(c*z+s*v)-(c*v-s*z)*(c*w+s*u) = u*z-v*w := by
  have h := congrArg (fun t => t*(u*z-v*w)) unit
  grind

/-- Applied to the two centred time differences, this bounds the
conditional variance for any of the trial rotations. -/
theorem rotation_norm (u w c s : F) (unit : c*c+s*s = 1) :
    (c*u-s*w)^2+(c*w+s*u)^2 = u^2+w^2 := by
  have h := congrArg (fun t => t*(u^2+w^2)) unit
  grind

variable [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F]

theorem three_wins (a b c d : F) (zero : a+b+c+d = 0) :
    a ≤ 0 ∨ b ≤ 0 ∨ c ≤ 0 ∨ d ≤ 0 := by grind

/-- If clipping at the lower end raises even one entry, the three
other upper bounds pay for that entry. Otherwise the sum only falls.
Adding one to each clipped score therefore gives mean at most one. -/
theorem capped (a b c d u : F) (f : F → F)
    (zero : a+b+c+d = 0)
    (cap : ∀ t, f t ≤ u)
    (floor : ∀ t, f t ≤ t ∨ f t = -(u+u+u)) :
    f a + f b + f c + f d ≤ 0 := by
  have := cap a
  have := cap b
  have := cap c
  have := cap d
  have := floor a
  have := floor b
  have := floor c
  have := floor d
  grind

end Spindle.Relay
