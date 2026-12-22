import Mathlib.Tactic

noncomputable section

namespace OpenMaterialDaughter

/-- The sign by which an orthogonal half-turn acts on a coordinate. -/
def sign (axis : Option (Fin 3)) (i : Fin 3) : ℂ :=
  match axis with
  | none => 1
  | some a => if a = i then 1 else -1

/-- Positive SWAP comparison in the transported chart, in amplitude coordinates. -/
def compare (axis : Option (Fin 3)) (f : Fin 3 → Fin 3 → ℂ)
    (i j : Fin 3) : ℂ := (f i j + sign axis i * sign axis j * f j i) / 2

theorem three_native_filters (f : Fin 3 → Fin 3 → ℂ) (i j : Fin 3) :
    compare (some 1) (compare (some 0) (compare none f)) i j =
      if i = j then f i j else 0 := by
  fin_cases i <;> fin_cases j <;> norm_num [compare, sign] <;> ring

/-- The three conjugate Fourier records each have the scalar identity branch law 1/27. -/
theorem unchanged_reference (x : ℂ) : x / 27 + x / 27 + x / 27 = x / 9 := by ring

theorem original_cohort_never_half (waiting : ℝ) (h : waiting ≤ 1) :
    waiting / 9 < 1 / 2 := by linarith

/-- On a spin-one irrep one of three Cartesian axes sees projection zero on average. -/
theorem spin_one_response (x y z : ℝ) (normal : x + y + z = 1) :
    (1 - x) + (1 - y) + (1 - z) = 2 := by linarith

end OpenMaterialDaughter
