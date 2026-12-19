import Std

/-! Pairwise conditions for a constant exponential scale change.
The timing intervals and the comoving null propagation formula
are hypotheses, tested on Spindle in RELAY_PERIOD.md. -/
namespace Spindle.RelayPeriod
open Lean.Grind
variable {K : Type} [CommRing K] [LE K] [LT K] [Std.IsLinearOrder K]
    [Std.LawfulOrderLT K] [OrderedRing K]

/-- At each end s,t are epoch factors and a,b are factors for
the two emission dates. Bound the crossed arrival terms as
s*c and t*d, with a lower bound l on c and an upper bound r on d. -/
theorem directed (a b s t c d l r : K)
    (hs : 0 ≤ s) (ht : 0 ≤ t) (low : l ≤ c) (high : d ≤ r)
    (equal : a*s - t*d = b*t - s*c) :
    (a+l)*s ≤ (b+r)*t := by
  have := OrderedRing.mul_le_mul_of_nonneg_left low hs
  have := OrderedRing.mul_le_mul_of_nonneg_left high ht
  grind

/-- Compose two offset lower bounds. -/
theorem along (a b s t u : K) (hb : 0 ≤ b) (first : a*s ≤ t) (next : b*t ≤ u) :
    (b*a)*s ≤ u := by
  have := OrderedRing.mul_le_mul_of_nonneg_left first hb
  grind

/-- A product larger than one cannot occur on a closed walk. -/
theorem closed (s prod : K) (positive : 0 < s) (loop : prod*s ≤ s) :
    prod ≤ 1 := by
  by_cases h : prod ≤ 1
  · exact h
  have high : 0 < prod-1 := by grind
  have := OrderedRing.mul_pos high positive
  grind

/-- The two delay rows in twentieths, with k = abs(HP) and l = log 2.
The three log epoch ratios must sum to zero. -/
theorem waitBound (k l a b c : K) (hk : 299 ≤ 100*k) (hl : 1000*l ≤ 694)
    (path : (27*k-20*l ≤ 20*a ∧ 27*k-20*l ≤ 20*b) ∨
            (67*k-20*l ≤ 20*a ∧ -13*k-20*l ≤ 20*b))
    (back : -40*k-20*l ≤ 20*c) (loop : a+b+c = 0) : False := by grind

end Spindle.RelayPeriod
