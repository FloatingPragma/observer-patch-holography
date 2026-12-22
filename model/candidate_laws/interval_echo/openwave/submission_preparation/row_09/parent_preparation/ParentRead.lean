import Mathlib

namespace OpenWave.ParentRead

open Matrix

/-- Each entry may be taken between any two fixed spectator indices. The rail
read has removed the off-diagonal parent blocks. The second read gives the
same exchange projection tensored with half the original spectator marginal. -/
theorem rail_then_exchange (a d s : ℂ) (hs : s ^ 2 = 1) :
    let p : Matrix (Fin 2) (Fin 2) ℂ := !![1 / 2, s / 2; s / 2, 1 / 2]
    p * !![a, 0; 0, d] * p = ((a + d) / 2) • p := by
  dsimp only
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Matrix.mul_apply, Fin.sum_univ_two, Matrix.smul_apply, smul_eq_mul] <;>
    ring_nf <;> simp [hs]

end OpenWave.ParentRead
