import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Finite readout implications for the unbooked birth comparison.
    The optical spectrum, Weyl lift, branch preservation of a physical
    operation, and calibration of the electric phase are external premises. -/

namespace ReciprocalSeam.OW23.Release

/-- Any history preserving the probability of each address also preserves
its sharp location record. The field and apparatus may change between reads. -/
theorem no_location_current {S : Type*} (weight : S → ℝ)
    (steps : List (S → S)) (start : S)
    (fixed : ∀ f ∈ steps, ∀ x, weight (f x) = weight x) :
    weight (steps.foldl (fun x f => f x) start) = weight start := by
  induction steps generalizing start with
  | nil => rfl
  | cons f rest ih =>
    rw [List.foldl_cons, ih]
    · exact fixed f List.mem_cons_self start
    · exact fun g h => fixed g (List.mem_cons_of_mem _ h)

/-- Contrasts from the blank and moved outcomes must agree after rescaling.
    The undisplayed third probability equals the moved probability. -/
theorem two_ports (x : ℝ) :
    (1+x)/2 - (1-x)/2 = x ∧
    2*((1+x)/4 - (1-x)/4) = x ∧ (1+x)/2 + 2*((1-x)/4) = 1 := by
  constructor
  · ring
  · constructor <;> ring

/-- The static line alone reaches half of the chosen slow reference
at the stated value of cosh s. -/
theorem half_line (c c0 z q : ℝ) (h : c0-c ≠ 0) (k : z-c ≠ 0) (p : q ≠ 0) :
    2*(q/(2*(z-c))) = q/(2*(c0-c)) ↔ z = 2*c0-c := by
  field_simp
  constructor <;> intro w <;> linarith

/-- The sign change of the difference of two sampled retarded lines.
    c,d are the two cosines, x,y their sines, z the common cosh s. -/
theorem line_difference (c d x y z : ℝ) (a : z-c ≠ 0) (b : z-d ≠ 0) :
    x/(2*(z-c)) - y/(2*(z-d)) =
      ((x-y)*z - (x*d-y*c))/(2*(z-c)*(z-d)) := by
  field_simp
  ring

/-- An observed phase proportional to the calibrated field history
fixes the same scalar at every resolved wait. -/
theorem common_gain (turn pulse gain : ℝ) (h : turn = gain*pulse)
    (ne : pulse ≠ 0) : turn/pulse = gain :=
  (div_eq_iff ne).mpr h

end ReciprocalSeam.OW23.Release
