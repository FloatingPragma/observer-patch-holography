import Std

/-! Order constraints on a proposed timing of the controlled returns.
The two dates at each station need only be ordered by that station.
Using a common difference unit in the later theorems adds a calibration. -/
namespace Spindle.Crossed

/-- On each enabled branch the peer input determines the remote choice. -/
theorem decode (x y : Nat) (hx : x ≤ 1) (hy : y ≤ 1) :
    (1+x = 2 ↔ x = 1) ∧
    (x = 1 → 2-(1+x*(1-y)) = y) ∧
    (x = 0 → 1+x*(1-y) = 1) := by
  rcases Nat.eq_zero_or_pos x with h|h
  · simp [h]
  · have : x = 1 := by omega
    subst x
    simp
    omega

open Lean.Grind
variable {F : Type} [CommRing F] [LE F] [LT F] [Std.IsLinearOrder F]
  [Std.LawfulOrderLT F] [OrderedRing F]

/-- Only the sender's strict order is required. Any composition of
order-preserving legs and an order-preserving relay preserves it. -/
theorem reversed (s t u v : F) (send : s < t) (back : v < u)
    (out wait reply : F → F)
    (h₁ : ∀ a b, a ≤ b → out a ≤ out b)
    (h₂ : ∀ a b, a ≤ b → wait a ≤ wait b)
    (h₃ : ∀ a b, a ≤ b → reply a ≤ reply b)
    (first : reply (wait (out s)) = u)
    (second : reply (wait (out t)) = v) : False := by
  have := h₃ _ _ (h₂ _ _ (h₁ s t (by grind)))
  grind

/-- If the arrival windows are accurate to a common radius e at
the receiving station, that radius must cover half the inversion. -/
theorem necessary_radius (u v first second e : F)
    (order : first ≤ second) (a : u-e ≤ first) (b : second ≤ v+e) :
    u-v ≤ e+e := by grind

omit [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F] in
/-- In a common clock coordinate with arbitrary independent origins,
the change in round-trip duration adds both sender gaps. -/
theorem excess (s t u v a : F) :
    ((u+a)-(s+a))-((v+a)-(t+a)) = (t-s)+(u-v) := by grind

/-- Under one constant direct round-trip duration d, a nonnegative
extra delay on each route must cover both gaps on the first route. -/
theorem wait_bound (s t u v d w z : F)
    (first : u-s = d+w) (second : v-t = d+z) (later : 0 ≤ z) :
    (t-s)+(u-v) ≤ w := by grind

omit [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F] in
/-- With one common period p and fixed contact phase at the sender. -/
theorem periods (p a : F) :
    ((41*p+a)-(22*p+a))-((38*p+a)-(27*p+a)) = 8*p := by grind

end Spindle.Crossed
