import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Conditional timing bounds. Each arm uses a direct transfer,
the reciprocal test and the last relay boundary of the reply. -/

namespace ReciprocalSeam.SharedRelays

structure Arm (d p L h : ℝ) : Prop where
  incoming : d ≤ p
  outgoing : d ≤ 2 - p
  forward : 3 + p + d ≤ 2 * L + h

/-- Both direct intervals end at the relay. The cap is on the mean
of two delays before the final rounding to the receiver's record. -/
structure Trial (p q L c : ℝ) : Prop where
  witness : ∃ d e h k : ℝ,
    Arm d p L h ∧ Arm e q L k ∧ d + e = L ∧ h + k ≤ 2*c

theorem localBounds {p q L c : ℝ} (h : Trial p q L c) :
    p ≤ L+c-2 ∧ q ≤ L+c-2 ∧ p+q ≤ 3*L+2*c-6 := by
  obtain ⟨d,e,r,s,⟨a₀,b,f⟩,⟨i,j,g⟩,z,w⟩ := h.witness
  have a : p+q ≤ 3*L+2*c-6 := by linarith
  refine ⟨by linarith, ?_, a⟩
  linarith

/-- The two occurrences of each shared edge run in opposite directions.
No identification of the individual flight lengths across trials. -/
theorem stable {p q r s t u x y z c ε : ℝ}
    (h : Trial p q x c) (k : Trial r s y c) (l : Trial t u z c)
    (left : 2-ε ≤ q+r) (right : 2-ε ≤ s+t) :
    14 - 4*c - 2*ε ≤ x + 3*y + z := by
  linarith only [(localBounds h).2.1, (localBounds k).2.2,
    (localBounds l).1, left, right]

theorem drift {p q r s t u x y z ε : ℝ}
    (h : Trial p q x 2) (k : Trial r s y 2) (l : Trial t u z 2)
    (left : 2-ε ≤ q+r) (right : 2-ε ≤ s+t)
    (hx : x < 511/500) (hy : y < 511/500) (hz : z < 511/500) :
    89/200 < ε := by
  linarith only [stable h k l left right,hx,hy,hz]

/-- When shared legs retain their lengths, the outer unshared flights
bound the two outside intervals. -/
theorem fixed {p q r s t u x y z c a b : ℝ}
    (h : Trial p q x c) (k : Trial r s y c) (l : Trial t u z c)
    (left : 2 = q+r) (right : 2 = s+t)
    (span : a+b = y) (first : x-a ≤ p) (last : z-b ≤ u) :
    11 - 3*c ≤ x + 2*y + z := by
  linarith only [(localBounds h).2.2, (localBounds k).2.2,
    (localBounds l).2.2, left, right, span, first, last]

assert_no_sorry localBounds
assert_no_sorry stable
assert_no_sorry drift
assert_no_sorry fixed

end ReciprocalSeam.SharedRelays
