import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.ParallelBand

open scoped InnerProductSpace

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]

/-- Equal squared norms and orthogonality on each complete public tape fix
    that tape's weight on every normalized coherent two-lane input. -/
theorem constant_joint_tape_weight {Tape : Type*}
    (left right : Tape → E) (weight : Tape → ℝ) (a b : ℂ)
    (normalized : ‖a‖ ^ 2 + ‖b‖ ^ 2 = 1)
    (left_weight : ∀ t, ‖left t‖ ^ 2 = weight t)
    (right_weight : ∀ t, ‖right t‖ ^ 2 = weight t)
    (orthogonal : ∀ t, ⟪left t, right t⟫_ℂ = 0) :
    ∀ t, ‖a • left t + b • right t‖ ^ 2 = weight t := by
  intro t
  have scaled_orthogonal : ⟪a • left t, b • right t⟫_ℂ = 0 := by
    rw [inner_smul_left, inner_smul_right, orthogonal, mul_zero, mul_zero]
  rw [@norm_add_sq ℂ, scaled_orthogonal]
  simp only [map_zero, mul_zero, add_zero]
  rw [norm_smul, norm_smul, mul_pow, mul_pow, left_weight, right_weight, ← add_mul,
    normalized, one_mul]

/-- A common branch scalar, when separately identified on both lanes,
    preserves their coherent relative coefficients on that branch. -/
theorem common_scalar_preserves_superposition
    (left right : E) (a b scalar : ℂ) :
    a • (scalar • left) + b • (scalar • right) = scalar • (a • left + b • right) := by
  rw [smul_add]
  congr 1 <;> rw [smul_smul, smul_smul, mul_comm]

/-- The two native comparison signs each have weight one half when
    the exchanged placements are orthogonal unit vectors. -/
theorem orthogonal_swap_signs (left swapped : E)
    (left_unit : ‖left‖ = 1) (swap_unit : ‖swapped‖ = 1)
    (orthogonal : ⟪left, swapped⟫_ℂ = 0) :
    ‖left + swapped‖ ^ 2 / 4 = 1 / 2 ∧ ‖left - swapped‖ ^ 2 / 4 = 1 / 2 := by
  constructor
  · rw [@norm_add_sq ℂ, orthogonal, left_unit, swap_unit]
    norm_num
  · rw [@norm_sub_sq ℂ, orthogonal, left_unit, swap_unit]
    norm_num

/-- Compose two recorded moves using the second move rate on the
    first-arrival cohort. The rates may also refer to a fixed tape. -/
theorem recorded_move_weight
    (start first second firstRate secondRate : ℝ)
    (first_move : first = start * firstRate)
    (second_move : second = first * secondRate) :
    second = start * (firstRate * secondRate) := by
  rw [second_move, first_move, mul_assoc]

/-- For orthogonal placements each specified moving sign contributes
    one quarter of the previous mass. Two specified moving signs
    therefore contribute one sixteenth. -/
theorem matched_recorded_moves
    (start first second : ℝ)
    (first_move : first = start / 4)
    (second_move : second = first / 4) :
    second = start / 16 := by
  rw [second_move, first_move]
  ring

/-- Pooling the signs, half of each layer's entering mass arrives.
    The second-arrival cohort is one quarter of the original mass. -/
theorem two_recorded_layers
    (start first second : ℝ)
    (first_move : first = start / 2)
    (second_move : second = first / 2) :
    second = start / 4 := by
  rw [second_move, first_move]
  ring

end OPH.MamenasVisser.ParallelBand
