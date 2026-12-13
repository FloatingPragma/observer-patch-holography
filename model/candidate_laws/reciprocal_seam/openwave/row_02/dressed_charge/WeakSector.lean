import Lean

/-!
Test a common speed and rest inertia without fixing either the
additive price or the speed. The hypotheses here are the proposed
free shell and its mechanical velocity, in one set of observer units.
-/

namespace ReciprocalSeam.WeakSector
open Lean.Grind OrderedRing

variable {F : Type} [CommRing F]

/-- Kinetic gain K, momentum p and speed v, with r the inverse
squared limiting speed. The unknown r cancels from the test. -/
theorem eliminate (K p v m r : F) (work : p*p=2*m*K+r*K*K)
    (motion : p=v*(m+r*K)) :
    m*K*v = p*p*v-p*K := by
  have a : p*p*v = (2*m*K+r*K*K)*v := by rw [work]
  have b : p*K = v*(m+r*K)*K := by rw [motion]
  grind

variable [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F]

/-- All larger lifts of a positive translation are excluded when
their signed momentum times speed exceeds twice the gain. -/
theorem alias (K p v m r : F) (work : p*p=2*m*K+r*K*K)
    (motion : p=v*(m+r*K)) (positive : 0 < K) (mass : 0 < m)
    (speed : 0 < v) (finite : 0 < r) : p*v < 2*K := by
  have hp := mul_pos (mul_pos (mul_pos finite positive) positive) speed
  have hq : 0 < p := by
    have := mul_pos finite positive
    have := mul_pos speed (show 0 < m+r*K by grind)
    grind
  have a : p*p*v = (2*m*K+r*K*K)*v := by rw [work]
  have b : p*K = v*(m+r*K)*K := by rw [motion]
  have h : (2*K-p*v)*p = r*K*K*v := by grind
  apply Classical.byContradiction
  intro hn
  have := mul_nonneg (show 0 ≤ p*v-2*K by grind) (show 0 ≤ p by grind)
  grind

/-- An independent lower bound on inertia exceeding the moving
estimate rejects every positive limiting speed at once. -/
theorem mismatch (K p v m r : F) (work : p*p=2*m*K+r*K*K)
    (motion : p=v*(m+r*K)) (separation : p*p*v-p*K < m*K*v) : False := by
  have := eliminate K p v m r work motion
  grind

end ReciprocalSeam.WeakSector
