import Mathlib

/-! The effective horizon attachment and the proper-clock conversion are
explicit and distinct premises. Raw journal versions supply neither. -/

namespace OPH.ReciprocalSeam.ContinuumTransfer

/-- `physical` is H t_P, `observed` is H times the duration of one
measured local tick, and `clock` is that tick in Planck times. `fraction`
is the ratio of the effective horizon's proper area to the area assigned
by the screen census and the independent per-cell calibration `pixel`. -/
theorem normalized_observer_rate
    (level : ℕ) (physical observed clock pixel fraction : ℝ)
    (vacuum : physical ^ 2 * (20 * (4 : ℝ) ^ level * pixel * fraction) = 4 * Real.pi)
    (stamp : observed = physical * clock) :
    ((2 : ℝ) ^ level * observed) ^ 2 * (pixel * fraction) = Real.pi * clock ^ 2 / 5 := by
  have four : (4 : ℝ) ^ level = ((2 : ℝ) ^ level) ^ 2 := by
    rw [← pow_mul, mul_comm level, pow_mul]
    norm_num
  rw [four] at vacuum
  rw [stamp]
  calc
    _ = clock ^ 2 / 20 * (physical ^ 2 * (20 * ((2 : ℝ) ^ level) ^ 2 * pixel * fraction)) := by ring
    _ = _ := by rw [vacuum]; ring

/-- Even an exact ladder of normalized observer rates cannot separate an
unknown common clock gain from an unknown horizon attachment on this read. -/
theorem common_clock_horizon_ambiguity
    (normalized pixel fraction clock gain : ℝ)
    (trace : normalized ^ 2 * (pixel * fraction) = Real.pi * clock ^ 2 / 5) :
    normalized ^ 2 * (pixel * (gain ^ 2 * fraction)) = Real.pi * (gain * clock) ^ 2 / 5 := by
  calc
    _ = gain ^ 2 * (normalized ^ 2 * (pixel * fraction)) := by ring
    _ = _ := by rw [trace]; ring

assert_no_sorry normalized_observer_rate
assert_no_sorry common_clock_horizon_ambiguity

end OPH.ReciprocalSeam.ContinuumTransfer
