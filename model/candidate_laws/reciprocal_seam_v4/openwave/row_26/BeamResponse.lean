import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite steps only. The relation to physical stress, the local
response hypothesis, and the correct observer survey are premises. -/
namespace ReciprocalSeam.BeamResponse

theorem signed (f g w z : ℝ) :
    ((1+w)*f/2)*((1+z)*g/2) - ((1-w)*f/2)*((1-z)*g/2)
      = (w+z)/2*(f*g) := by ring

/-- In coordinates with k₀ = 1, the three equations from the gradients
eⁱ − kᵢ e⁰ and symmetry determine every entry of the image. -/
theorem parallel (k : Fin 4 → ℝ) (hk : k 0 = 1)
    (B : Fin 4 → Fin 4 → ℝ) (symm : ∀ i j, B i j = B j i)
    (div : ∀ i j, i ≠ 0 → B i j = k i * B 0 j) (i j : Fin 4) :
    B i j = B 0 0 * k i * k j := by
  have all (a b : Fin 4) : B a b = k a * B 0 b := by
    by_cases h : a = 0
    · rw [h, hk, one_mul]
    · exact div a b h
  rw [all i j, symm 0 j, all j 0]
  ring

/-- The tenth dyad has all nine coordinates nonzero in the first basis.
Applying the map and comparing coordinates forces all gains to agree. -/
theorem common (c g : Fin 9 → ℝ) (t : ℝ)
    (support : ∀ i, c i ≠ 0)
    (compare : ∀ i, g i * c i = t * c i) : ∀ i, g i = t :=
  fun i => mul_right_cancel₀ (support i) (compare i)

/-- Conditional means at the blank may themselves vary under the drive.
This is the finite product-rule balance after taking first derivatives. -/
theorem gap (entropy dp z₀ z₁ leakage : ℝ) (hp : dp ≠ 0) :
    entropy + (z₁-z₀)*dp + leakage = 0 ↔ z₀-z₁ = (entropy+leakage)/dp := by
  rw [eq_div_iff hp]
  constructor <;> intro h
  · calc
      _ = entropy + leakage - (entropy + (z₁-z₀)*dp + leakage) := by ring
      _ = _ := by rw [h, sub_zero]
  · calc
      _ = (entropy + leakage) - (z₀-z₁)*dp := by ring
      _ = 0 := by rw [h, sub_self]

assert_no_sorry signed
assert_no_sorry parallel
assert_no_sorry common
assert_no_sorry gap

end ReciprocalSeam.BeamResponse
