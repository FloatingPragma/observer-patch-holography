import Mathlib.Tactic

namespace ReciprocalSeam.PairedPhaseReference

/-- Difference of the accumulated rest actions when the two stock labels are
interchanged between the same measured arm and partner durations. The
definition assumes the rest action on both stations and a common time chart. -/
def restActionDifference (lower upper arm partner : ℝ) : ℝ :=
  (lower * arm + upper * partner) - (upper * arm + lower * partner)

/-- A proven proper-time readout under that hypothesis measures a weak splitting. -/
theorem splitting (lower upper arm partner : ℝ) :
    restActionDifference lower upper arm partner = (lower - upper) * (arm - partner) := by
  unfold restActionDifference
  ring

/-- A common weak-single rest energy shift cannot change these records, even
when observers vary both proper durations. -/
theorem common_shift (lower upper arm partner offset : ℝ) :
    restActionDifference (lower + offset) (upper + offset) arm partner =
      restActionDifference lower upper arm partner := by
  rw [splitting, splitting]
  ring

/-- With a resolved action (in energy × time units), a nonzero measured
duration contrast and one independently measured upper-to-vacancy energy,
the lower-to-vacancy energy is fixed. Phase unwrapping and the proper-time
action on the actual pair are premises for supplying that action. -/
theorem lower_above_vacancy (lower upper vacancy arm partner action : ℝ)
    (hdiff : arm ≠ partner)
    (haction : restActionDifference lower upper arm partner = action) :
    lower - vacancy = action / (arm - partner) + (upper - vacancy) := by
  rw [← haction, splitting, mul_div_cancel_right₀ _ (sub_ne_zero.mpr hdiff)]
  ring

end ReciprocalSeam.PairedPhaseReference

namespace ReciprocalSeam.SameTagPhaseReference

/-- The two branches carry the same stock. With a measured proper-duration
contrast and its calibrated unwrapped rest action, one offset is detectable.
Equal durations are the matching control. -/
theorem rest_offset_visible (rest shift home peer : ℝ)
    (ht : home ≠ peer) (hs : shift ≠ 0) :
    (rest + shift) * (peer - home) ≠ rest * (peer - home) := by
  intro h
  have hzero : shift * (peer - home) = 0 := by linarith
  exact (mul_ne_zero hs (sub_ne_zero.mpr ht.symm)) hzero

/-- The first proper-duration comparison fixes the rest-action slope.
The second action is a prediction with no second energy anchor. -/
theorem held_out_action (rest firstDuration nextDuration firstAction : ℝ)
    (ht : firstDuration ≠ 0)
    (hfirst : firstAction = rest * firstDuration) :
    rest * nextDuration = firstAction / firstDuration * nextDuration := by
  rw [hfirst, mul_div_cancel_right₀ _ ht]

end ReciprocalSeam.SameTagPhaseReference
