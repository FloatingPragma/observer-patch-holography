import Mathlib.Data.Matrix.Basic
import Mathlib.Tactic

namespace OPH.MamenasVisser.LinkPairing

/-- Columns of the unnormalized home and link Bell embeddings, in the
physical order (marked triplet, home reference, proposed dual link). -/
abbrev Slots := Fin 3 × Fin 3 × Fin 3

def home : Matrix Slots (Fin 3) ℚ :=
  fun t j => if t.1.val = t.2.1.val ∧ t.2.2.val = j.val then 1 else 0

def link : Matrix Slots (Fin 3) ℚ :=
  fun t j => if t.1.val = t.2.2.val ∧ t.2.1.val = j.val then 1 else 0

private theorem finite_gram (i j : Fin 3) :
    (home.transpose * home) i j = 3 * (if i.val = j.val then 1 else 0) ∧
    (link.transpose * link) i j = 3 * (if i.val = j.val then 1 else 0) ∧
    (home.transpose * link) i j = (if i.val = j.val then 1 else 0) := by
  fin_cases i <;> fin_cases j <;>
    norm_num [Matrix.mul_apply, Matrix.transpose_apply, home, link,
      Fintype.sum_prod_type, Fin.sum_univ_three, show (2 : Fin 3) ≠ 0 by decide]

theorem home_gram : home.transpose * home = (3 : ℚ) • (1 : Matrix (Fin 3) (Fin 3) ℚ) := by
  ext i j
  simpa [Matrix.smul_apply, Matrix.one_apply, Fin.ext_iff] using (finite_gram i j).1

theorem link_gram : link.transpose * link = (3 : ℚ) • (1 : Matrix (Fin 3) (Fin 3) ℚ) := by
  ext i j
  simpa [Matrix.smul_apply, Matrix.one_apply, Fin.ext_iff] using (finite_gram i j).2.1

theorem crossed_gram : home.transpose * link = 1 := by
  ext i j
  simpa [Matrix.one_apply, Fin.ext_iff] using (finite_gram i j).2.2

private theorem reverse_gram : link.transpose * home = 1 := by
  simpa [Matrix.transpose_mul] using congrArg Matrix.transpose crossed_gram

/-- After dividing each outer product by 3 to normalize the Bell columns,
this identity reads Q P Q = Q/9. Its adjoint-exchanged version follows by
swapping the home and link labels. -/
theorem link_home_link :
    (link * link.transpose) * (home * home.transpose) * (link * link.transpose) =
      link * link.transpose := by
  calc
    _ = link * (link.transpose * home) *
        (home.transpose * link) * link.transpose := by simp only [Matrix.mul_assoc]
    _ = _ := by rw [reverse_gram, crossed_gram, Matrix.mul_one, Matrix.mul_one]

end OPH.MamenasVisser.LinkPairing
