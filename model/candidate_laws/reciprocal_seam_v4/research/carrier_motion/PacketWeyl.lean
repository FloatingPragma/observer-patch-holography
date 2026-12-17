import Mathlib.Data.Matrix.Mul
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.PacketWeyl
open Matrix

/-- The exterior and inner rows recover the same differences of weights. -/
theorem recover {ι : Type} [Fintype ι] [DecidableEq ι]
    (E M L K : Matrix ι ι ℝ) (u : ι → ℝ)
    (e : L*E=1) (m : K*M=1) :
    M.mulVec (L.mulVec (E.mulVec u)) = M.mulVec u ∧
    E.mulVec (K.mulVec (M.mulVec u)) = E.mulVec u := by
  have a : L.mulVec (E.mulVec u) = u := by rw [mulVec_mulVec,e,one_mulVec]
  have b : K.mulVec (M.mulVec u) = u := by rw [mulVec_mulVec,m,one_mulVec]
  rw [a,b]
  exact ⟨rfl,rfl⟩

/-- Reversing a Weyl pair changes the phase. Both signs remain linear
in the mixture of the unrotated products. -/
theorem order (x y c s : ℝ) :
    (c*x+s*y)-(c*x-s*y) = 2*s*y ∧
    (c*y-s*x)-(c*y+s*x) = -2*s*x := by
  constructor <;> ring

/-- A hidden strict lottery contributes the mean of the two arms. -/
theorem unread (x y c s : ℝ) :
    ((x+(c*x-s*y))/2,(y+(c*y+s*x))/2) =
    (((1+c)*x-s*y)/2,((1+c)*y+s*x)/2) := by
  congr 1 <;> ring

/-- Positive mixing gives one entry allowance per calibration family. -/
theorem mixture {ι : Type} [Fintype ι] (p x : ι → ℝ) (r : ℝ)
    (h : ∀ i, 0 ≤ p i) (total : ∑ i, p i = 1)
    (bound : ∀ i, |x i| ≤ r) :
    |∑ i, p i*x i| ≤ r := by
  calc
    _ ≤ ∑ i, |p i*x i| := Finset.abs_sum_le_sum_abs ..
    _ ≤ ∑ i, p i*r := by
      apply Finset.sum_le_sum
      intro i _
      rw [abs_mul, abs_of_nonneg (h i)]
      exact mul_le_mul_of_nonneg_left (bound i) (h i)
    _ = r := by rw [← Finset.sum_mul,total,one_mul]

assert_no_sorry recover
assert_no_sorry order
assert_no_sorry unread
assert_no_sorry mixture

end ReciprocalSeamV4.PacketWeyl
