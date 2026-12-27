import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

/-!
# Clock shapes: what four ordered intervals exclude

**What is read.** Two observers each record positive intervals between returned questions on
their own clocks, once in a quiet series and once in a changed series. The comparisons are
strict orders between intervals of one series, read on the two books.

**What is assumed.** A proposed account rescales every interval of the first observer's clock
by one positive factor `a` and every interval of the second observer's clock by one positive
factor `b` between the two series. No common period, no equal flight time in the two
directions and no unit of time enter.

**What follows.** An interval that was the shorter one and is the longer one after the change
needs the larger factor (`larger_gain`). Two such reversals in opposite directions have no pair
of factors (`incompatible_rescalings`). Three observers with symmetric signal delays and
strictly monotone clocks cannot record the order pattern strict, strict, tied
(`reciprocal_cycle`). The counters of a returned display fix the elapsed counts on the two
books (`returned_display`), and these counts are the same for every division of one period into
an outgoing and a returning delay (`display_split`).
-/

set_option autoImplicit false

namespace OPH.ObserverClockShapes

/-- If `y < x` on the quiet series and `a * x < b * y` after the two clocks are rescaled by the
positive factors `a` and `b`, then `a < b`. -/
theorem larger_gain {x y a b : ℝ} (hy : 0 < y) (ha : 0 < a)
    (quiet : y < x) (changed : a * x < b * y) : a < b := by
  have strict : a * y < b * y := lt_trans (mul_lt_mul_of_pos_left quiet ha) changed
  exact lt_of_not_ge fun h => (not_lt_of_ge (mul_le_mul_of_nonneg_right h hy.le)) strict

/-- Four strict comparisons of positive intervals exclude one constant rate change per clock:
`y < x`, `v < u`, `a * x < b * y` and `b * u < a * v` have no positive solution `a`, `b`. -/
theorem incompatible_rescalings {x y u v a b : ℝ}
    (hy : 0 < y) (hv : 0 < v) (ha : 0 < a) (hb : 0 < b)
    (quietA : y < x) (quietB : v < u)
    (openB : a * x < b * y) (openA : b * u < a * v) : False := by
  have ab := larger_gain hy ha quietA openB
  have ba := larger_gain hv hb quietB openA
  exact (not_lt_of_ge ab.le) ba

/-- Three observers with source epochs `sa`, `sb`, `sc`, symmetric delays `ab`, `ac`, `bc` and
strictly monotone clocks cannot record: at the first the signal of the third before that of
the second, at the second the signal of the first before that of the third, and at the third
the two signals tied. -/
theorem reciprocal_cycle (ab ac bc sa sb sc : ℝ) (a b c : ℝ → ℝ)
    (ha : StrictMono a) (hb : StrictMono b) (hc : StrictMono c)
    (atA : a (sc + ac) < a (sb + ab))
    (atB : b (sa + ab) < b (sc + bc))
    (atC : c (sb + bc) = c (sa + ac)) : False := by
  have h₁ := ha.lt_iff_lt.mp atA
  have h₂ := hb.lt_iff_lt.mp atB
  have h₃ := hc.injective atC
  linarith

/-- Counters of two books in a returned display. The far display follows the far wire by one
count, the release follows the far display by `holdReflector` counts, the sender's count from
launch to the returning wire equals the reflector's count from its display to the release, and
the home display follows the returning wire by `1 + holdSender` counts. Then the sender reads
`1 + holdReflector + holdSender` counts from launch to display, and `1 + holdSender` once the
reflector's reported hold is subtracted. -/
theorem returned_display {launch farWire farDisplay release backWire display
    holdReflector holdSender : ℕ}
    (farGate : farDisplay = farWire + 1)
    (replyGate : release = farDisplay + holdReflector)
    (pairedDebits : backWire - launch = release - (farWire + 1))
    (noWrap : launch ≤ backWire)
    (homeGate : display = backWire + 1 + holdSender) :
    display - launch = 1 + holdReflector + holdSender ∧
      display - launch - (release - farDisplay) = 1 + holdSender := by
  omega

/-- For every division of one period into an outgoing delay `phase` and a returning delay
`1 - phase` with `phase < 1`, the returning delay is positive and the two elapsed readings are
`1 + w + d` and `1 + d`. The two readings do not depend on `phase`. -/
theorem display_split (phase w d : ℚ) (late : phase < 1) :
    0 < 1 - phase ∧
    phase + w + (1 - phase) + d = 1 + w + d ∧
    phase + w + (1 - phase) + d - w = 1 + d := by
  exact ⟨by linarith, by linarith, by linarith⟩

#print axioms larger_gain
#print axioms incompatible_rescalings
#print axioms reciprocal_cycle
#print axioms returned_display
#print axioms display_split

end OPH.ObserverClockShapes
