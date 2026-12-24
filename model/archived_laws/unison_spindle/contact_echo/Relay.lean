import Std

/-! A relay responds to a random choice only when the incoming total is odd.
The meter comparisons use one of four assignments with equal probability.
All scores for the four assignments use one fixed detector direction. -/
namespace Spindle.Relay

/-- Only one incoming total can enable the relay. -/
theorem one_odd (n : Nat) :
    (n % 2 = 1 ∧ (n+1) % 2 = 0) ∨ (n % 2 = 0 ∧ (n+1) % 2 = 1) := by omega

/- The source pair has odd total 2*k+1. Its peer leaves with k+x.
The next pair includes a third home carrying d. At the receiver
the input from that home is floor((k+x+d+y)/2). -/
def received (k d x y : Nat) := (k+x+d+y)/2

/-- Every strict decision identifies the peer's award. -/
theorem individual (k d x y : Nat) (hx : x ≤ 1) (hy : y ≤ 1) :
    (received k d x y < (k+d+1)/2 → x = 0) ∧
    (received k d x y > (k+d+1)/2 → x = 1) := by
  unfold received
  omega

/-- At equality both awards remain possible, so abstention is necessary. -/
theorem unresolved (k d : Nat) :
    received k d 0 1 = (k+d+1)/2 ∧ received k d 1 0 = (k+d+1)/2 := by
  unfold received
  omega

/-- Of the four assignments, 01 and 10 always tie. Exactly one
of 00 and 11 differs, hence the one-quarter resolution probability
for two independent fair choices. -/
theorem one_in_four (k d : Nat) :
    let m := (k+d+1)/2
    (received k d 0 0 = m ∧ m < received k d 1 1) ∨
    (received k d 0 0 < m ∧ m = received k d 1 1) := by
  dsimp [received]
  omega

/-- With the second sign known, the input either carries the first
award exactly or is independent of it. One of the two second signs passes. -/
theorem marked (k d y : Nat) :
    (received k d 1 y = received k d 0 y + (k+d+y)%2) ∧
    (k+d)%2 + (k+d+1)%2 = 1 := by
  unfold received
  omega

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

/-- In the equal-period interpretation the round trip, less the
relay wait, depends only on the two within-report offsets. -/
theorem subtract_period (a b p u v : F) :
    ((a+p+u)-a) - ((b+p)-(b+v)) = u+v := by grind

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
