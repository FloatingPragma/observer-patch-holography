import Std

/-! Conditional return on a graph. The labels count reports of the
named stations. Locality and earliest injection are hypotheses.
No duration or common spacetime is assumed. -/
namespace Spindle.Return

variable {Edge : Type} (near : Edge → Nat) (d : Nat)
  (changed : Nat → Edge → Prop)
  (first : ∀ i, changed 0 i → d = 0 ∧ near i = 0)
  (step : ∀ t i, changed (t+1) i →
    (d ≤ t+1 ∧ near i = 0) ∨ ∃ j, changed t j ∧ near i ≤ near j + 1)

include first step in
/-- A changed close or outgoing link at a contact has either a direct
injection from the remote circuits or a predecessor on a shared ring.
Here near is the smaller endpoint distance from the remote corners. -/
theorem front (t : Nat) (i : Edge) (h : changed t i) : d + near i ≤ t := by
  induction t generalizing i with
  | zero =>
    obtain ⟨hd, hi⟩ := first i h
    omega
  | succ t ih =>
    rcases step t i h with ⟨hd, hi⟩ | ⟨j, hj, hdist⟩
    · omega
    · have := ih j hj
      omega

include first step in
/-- A sending circuit has no contact closer than d−1. A loop reads
incoming links, one report after the corresponding outgoing links. -/
theorem return_bounds (t : Nat) (close loop : Prop)
    (electric : close → ∃ i, changed t i ∧ d ≤ near i + 1)
    (magnetic : loop → ∃ s i, t = s + 1 ∧ changed s i ∧ d ≤ near i + 1) :
    (close → 2*d ≤ t+1) ∧ (loop → 2*d ≤ t) := by
  constructor
  · intro hc
    obtain ⟨i, hi, hnear⟩ := electric hc
    have := front near d changed first step t i hi
    omega
  · intro hl
    obtain ⟨s, i, ht, hi, hnear⟩ := magnetic hl
    have := front near d changed first step s i hi
    omega

open Lean.Grind
variable {F : Type} [CommRing F]

/-- At fixed incoming total, the two equally weighted allocations
place half the sum at each end in expectation. -/
theorem expected_change (x y a b : F) (total : a+b = x+y) :
    (a-x)+(b-x) = y-x := by grind

/-- Two increments share the middle detector. Combine coefficients
before computing its contribution to the error. -/
theorem shared_error (x y z a b : F) :
    a*(y-x)+b*(z-y) = -a*x + (a-b)*y + b*z := by grind

/-- The ratio test polynomial, without dividing by the total. -/
theorem inversion (a b t v c u k : F) :
    (b-t*a)^2-k*(u-2*t*c+t^2*v) =
      (a^2-k*v)*t^2 + 2*(k*c-a*b)*t + (b^2-k*u) := by grind

end Spindle.Return
