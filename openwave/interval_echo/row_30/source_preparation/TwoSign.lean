import Mathlib

namespace OpenWave.TwoSign

/-- For either sign absorb the observed sign into `a`, so the surviving
projector (including a finer read) has eigenvalue +1. -/
theorem orthogonal_compression {n : ℕ} (a p d : Matrix (Fin n) (Fin n) ℂ)
    (hleft : p * a = p) (hright : a * p = p) (hcross : a * d = -(d * a)) :
    p * d * p = 0 := by
  have h : p * d * p = -(p * d * p) := calc
    p * d * p = (p * a) * d * p := by rw [hleft]
    _ = p * (a * d) * p := by rw [mul_assoc p a d]
    _ = -(p * d * (a * p)) := by rw [hcross]; noncomm_ring
    _ = -(p * d * p) := by rw [hright]
  ext i j
  have he := congrArg (fun m : Matrix (Fin n) (Fin n) ℂ => m i j) h
  simp only [Matrix.neg_apply] at he
  change (p * d * p) i j = 0
  linear_combination (1 / 2 : ℂ) * he

/-- The observed diagonal component is the complete conditional coefficient. -/
theorem signed_compression {n : ℕ} (a p d : Matrix (Fin n) (Fin n) ℂ) (v : ℂ)
    (hleft : p * a = p) (hright : a * p = p) (hid : p * p = p)
    (hcross : a * d = -(d * a)) :
    p * (v • a + d) * p = v • p := by
  rw [mul_add, add_mul, orthogonal_compression a p d hleft hright hcross, add_zero,
      Matrix.mul_smul, hleft, Matrix.smul_mul, hid]

end OpenWave.TwoSign
