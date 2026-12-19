import Std

/-! A fixed dipole direction of a proposed regular ball.
    The input for one interval is its impulse I and first moment M.
    The comparison uses the radial value multiplied by the interval width.
    No duration or first moment needs to be inferred from a repair label. -/

namespace Spindle.Radial
open Lean.Grind

variable {R : Type} [CommRing R]

def scaled (a b I M : R) : R := 2*M - (a+b)*I

/-- Eliminate both unknown first moments using three overlapping balls. -/
theorem cancel (a b c I J M N : R) :
    scaled a c (I+J) (M+N) - scaled a b I M - scaled b c J N =
      (b-a)*J - (c-b)*I := by
  unfold scaled
  grind

/-- A missing direction forces the impulse ratios on adjoining intervals. -/
theorem ratio {a b c I J M N : R}
    (left : scaled a b I M = 0) (right : scaled b c J N = 0)
    (whole : scaled a c (I+J) (M+N) = 0) :
    (b-a)*J = (c-b)*I := by
  have h := cancel a b c I J M N
  rw [left, right, whole] at h
  grind

variable [LE R] [LT R] [Std.IsLinearOrder R] [Std.LawfulOrderLT R] [OrderedRing R]

/-- Every pair with opposite signed integrals witnesses a nonzero radial
    value. The intervals can have any strictly positive durations. -/
theorem opposite {a b c I J M N : R} (x : 0 < b-a) (y : 0 < c-b)
    (u : I < 0) (v : 0 < J) :
    ¬ (scaled a b I M = 0 ∧ scaled b c J N = 0 ∧ scaled a c (I+J) (M+N) = 0) := by
  intro h
  have eq := ratio h.1 h.2.1 h.2.2
  have pos := OrderedRing.mul_pos x v
  have neg := OrderedRing.mul_lt_mul_of_pos_left u y
  rw [eq] at pos
  grind

/-- A single nonnegative witness on the oriented ray is enough.
    The bound concerns the means, with detector uncertainty handled separately. -/
theorem weighted {ι : Type} (xs : List ι) (I w : ι → R)
    (hw : ∀ i, 0 ≤ w i) (hi : ∀ i, 0 ≤ I i) :
    0 ≤ (xs.map (fun i => w i * I i)).sum := by
  induction xs with
  | nil => simp
  | cons i xs ih =>
    simp only [List.map_cons, List.sum_cons]
    have h := OrderedRing.mul_nonneg (hw i) (hi i)
    grind

end Spindle.Radial
