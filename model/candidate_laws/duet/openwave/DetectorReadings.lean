import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Reading a probe orientation and a later ready answer

The hypotheses below are relations between real detector probabilities.
The Python instruments check the applications to the specified Duet histories.
-/

set_option autoImplicit false

namespace Duet.Detectors

/-- First row without an extra tick, second row with one.
The columns are a neutral reference and a round trip.
Here x + iy is the interference amplitude, c and s are cosine
and sine of the link increment, a and b those of the tick. -/
def contrastDet (x y c s a b k t : ℝ) : ℝ :=
  x * (k * ((x*a + y*b)*c + t*(y*a - x*b)*s)) -
  (x*c + t*y*s) * (k * (x*a + y*b))

theorem det_identity (x y c s a b k t : ℝ) :
    contrastDet x y c s a b k t = -t * (k * (x^2 + y^2) * s * b) := by
  unfold contrastDet
  ring

theorem orientation {x y c s a b k t : ℝ}
    (amplitude : 0 < x^2 + y^2) (scale : 0 < k) (link : 0 < s) (clock : 0 < b) :
    contrastDet x y c s a b k t < 0 ↔ 0 < t := by
  rw [det_identity, neg_mul, neg_neg_iff_pos]
  have hp := mul_pos (mul_pos (mul_pos scale amplitude) link) clock
  exact ⟨fun h => pos_of_mul_pos_left h hp.le, fun h => mul_pos h hp⟩

/-- The second quadrature uses only real contrasts from the first row. -/
theorem return_quadrature (x y c s t : ℝ) (link : s ≠ 0) :
    (x*c + t*y*s - c*x) / s = t*y := by
  apply (div_eq_iff link).mpr
  ring

/-- A first-question release has two possible incoming scores.
The masses include the probability of the release itself. -/
structure Hit where
  ground : ℝ
  one : ℝ

def payment (h : Hit) := h.ground + h.one

def label (h : Hit) (noise strength : ℝ) :=
  noise * h.ground + (noise + strength) * h.one

/-- On a miss the receiver keeps its ground readiness p.
On a hit the sharp phase meter splits score zero equally between
ground and upper. The score-one subspace has one readiness m. -/
noncomputable def nextReady (h : Hit) (p g m d : ℝ) :=
  (1 - h.ground - h.one)*p + h.ground*(g+d)/2 + h.one*m

/-- No division by the rate of successful releases. -/
theorem clock_from_records (h : Hit) (noise strength p g m d : ℝ)
    (meter : strength ≠ 0) :
    nextReady h p g m d =
      p + payment h * ((g+d)/2-p) +
        ((label h noise strength - noise * payment h) / strength) * (m-(g+d)/2) := by
  unfold nextReady label payment
  field_simp
  ring

/-- The independently calibrated three ready rates fix the direction. -/
theorem clock_order {g m d : ℝ} (gpos : 0 < g) (gap : m^2 < g*d) :
    m < (g+d)/2 := by
  apply lt_of_mul_lt_mul_left _ (le_of_lt gpos)
  nlinarith [sq_nonneg (g - m)]

/-- Equal payment rates and a higher frequency of work label one
force a lower chance of a second tick on the supplied instrument. -/
theorem more_labels_fewer_ticks {left right : Hit} {noise strength p g m d : ℝ}
    (meter : 0 < strength) (gpos : 0 < g) (gap : m^2 < g*d)
    (pay : payment left = payment right)
    (readout : label left noise strength > label right noise strength) :
    nextReady left p g m d < nextReady right p g m d := by
  rw [clock_from_records left noise strength p g m d meter.ne',
      clock_from_records right noise strength p g m d meter.ne', pay]
  have compare := div_lt_div_of_pos_right
    (sub_lt_sub_right readout (noise * payment right)) meter
  exact add_lt_add_right (mul_lt_mul_of_neg_right compare (sub_neg.mpr (clock_order gpos gap))) _

end Duet.Detectors
