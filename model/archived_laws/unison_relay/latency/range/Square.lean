import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry
import ObserverPatchHolography.EinsteinBranch.DecoderPremiseGates

/-!
# Two launches, two receivers

This arithmetic starts with visibility bins on calibrated wall clocks.
Row offsets include transmitter delay, column offsets include receiver
delay. The shared physical localization and transfer of a causal bound
to the second preparation are independent inputs.
-/

namespace UnisonRelay.Latency.Range

/-- The two lag-three lower bounds and the two lag-one upper bounds.
An arbitrary delay at each endpoint cancels. The remaining term is
the part of timing that depends jointly on the route. -/
theorem square {a b c d x y u v p q r s : ℝ}
    (outgoing : 2 < a + x + u + p)
    (answer : 2 < d + y + v + s)
    (localA : b + x + v + q ≤ 1)
    (localB : c + y + u + r ≤ 1) :
    2 < a + d - b - c + (p + s - q - r) := by linarith

/-- A successful reply fits the same two-period budget even with
nonnegative waiting. This uses no symmetry or distance formula. -/
theorem needs_interaction {a b c d cross wait : ℝ}
    (bin : 2 < a + d - b - c + cross)
    (receipt : a + wait + d ≤ 2) :
    b + c + wait < cross := by linarith

theorem no_additive_timing {a b c d wait : ℝ}
    (bin : 2 < a + d - b - c + 0)
    (receipt : a + wait + d ≤ 2)
    (bw : 0 ≤ b) (cw : 0 ≤ c) (nw : 0 ≤ wait) :
    False := by linarith [needs_interaction bin receipt]

theorem differenced_angle {far near cross : ℝ}
    (bin : 2 < far + far - near - near + cross) :
    1 < far - near + cross / 2 := by linarith

theorem between_sources {a b c d cross dist : ℝ}
    (bin : 2 < a + d - b - c + cross)
    (triangle1 : a ≤ dist + c) (triangle2 : d ≤ dist + b) :
    1 < dist + cross / 2 := by linarith

/-- If both geometries deliver the same data at the observation
deadlines, no function of just these data recovers their different
travel times. The equal deadline samples need a separate witness. -/
theorem range_not_identified {World Record : Type*}
    (samples : World → Record) (travel : World → ℝ)
    (a b : World) (same : samples a = samples b) (diff : travel a ≠ travel b) :
    ¬ ∃ decode : Record → ℝ, ∀ w, decode (samples w) = travel w :=
  OPH.EinsteinBranch.DecoderPremiseGates.prefix_does_not_identify
    samples travel a b same diff

assert_no_sorry square
assert_no_sorry needs_interaction
assert_no_sorry no_additive_timing
assert_no_sorry differenced_angle
assert_no_sorry between_sources
assert_no_sorry range_not_identified

end UnisonRelay.Latency.Range
