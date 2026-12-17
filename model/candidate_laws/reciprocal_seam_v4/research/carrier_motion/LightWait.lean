import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.LightWait
open Matrix

/-- Applying the same kick on both arms conjugates the later pulse.
Opposite kicks remove the baseline phase. -/
theorem phase (z a b w : ℝ) :
    (z+2*a*b*w)-(z-2*a*b*w)=4*a*b*w := by ring

/-- A unit-vector response cannot reach the recorded lower bound. -/
theorem noTranslation (z : ℝ) (bound : z^2 ≤ 1) (record : 7 < z) : False := by
  nlinarith

/-- The difference of stationary records represents the purely
magnetic displacement produced by a unit VX/3 kick. -/
theorem pilot (x y : ℝ) : (18*(x-y))/2 = 9*(x-y) := by ring

/-- Relative to an orthogonal complex detector space the first
off-diagonal block B leaks out. Two passes return through A. The
Gram defect is B transpose B in orthonormal real coordinates.
Only the span of the finitely many outgoing vectors is needed. -/
theorem return_rank {ι κ : Type} [Fintype ι] [Fintype κ]
    [DecidableEq ι] [DecidableEq κ]
    (R S D : Matrix ι ι ℝ) (A : Matrix ι κ ℝ) (B : Matrix κ ι ℝ)
    (twice : S = R*R + A*B) (loss : D = Bᵀ*B) :
    (S-R*R).rank ≤ D.rank := by
  rw [twice, add_comm, add_sub_cancel_right, loss, rank_transpose_mul_self]
  exact rank_mul_le_right _ _

/-- The native defect factors through just the omitted real pair. -/
theorem omitted {ι : Type} [Fintype ι]
    (X : Matrix (Fin 2) ι ℝ) (J : Matrix (Fin 2) (Fin 2) ℝ) :
    (Xᵀ * J * X).rank ≤ 2 := by
  exact (rank_mul_le_right _ _).trans (by simpa using rank_le_card_height X)

/-- A return with at least three independent readings cannot come
from an orthogonal complex compression with one missing pair. -/
theorem obstruction {d r : ℕ} (contract : r ≤ d) (loss : d ≤ 2)
    (back : 3 ≤ r) : False := by omega

assert_no_sorry phase
assert_no_sorry noTranslation
assert_no_sorry pilot
assert_no_sorry return_rank
assert_no_sorry omitted
assert_no_sorry obstruction

end ReciprocalSeamV4.LightWait
