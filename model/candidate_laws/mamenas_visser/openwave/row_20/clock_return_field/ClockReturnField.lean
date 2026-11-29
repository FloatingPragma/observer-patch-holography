import Mathlib

open scoped Kronecker

namespace OPH.MamenasVisser.ClockReturnField

variable {S C : Type*} [Fintype S] [Fintype C] [DecidableEq S] [DecidableEq C]

/-- Independent local spatial and signed-counter instruments factor at every finite age. -/
theorem product_walk (P : Matrix S S ℚ) (K : Matrix C C ℚ) (n : ℕ) :
    (P ⊗ₖ K) ^ n = (P ^ n) ⊗ₖ (K ^ n) := by
  induction n with
  | zero => simp
  | succ n ih => rw [pow_succ, ih, ← Matrix.mul_kronecker_mul, ← pow_succ, ← pow_succ]

/-- The slice at the return address is the occupation of the product instrument. -/
theorem same_age_return (P : Matrix S S ℚ) (K : Matrix C C ℚ)
    (n : ℕ) (s x : S) (z : C) :
    ∑ t ∈ Finset.range n, ((P ⊗ₖ K) ^ t) (s,z) (x,z) =
      ∑ t ∈ Finset.range n, (P ^ t) s x * (K ^ t) z z := by
  simp only [product_walk]
  rfl

/-- A balanced string of 2n independent signs returns a signed counter to zero. -/
def fairReturn (n : ℕ) : ℚ := (n.centralBinom : ℚ) / 4^n

theorem fairReturn_zero : fairReturn 0 = 1 := by norm_num [fairReturn]

/-- This recursion is the age weighting derived from a single local equality comparison. -/
theorem fairReturn_succ (n : ℕ) :
    (2 * (n : ℚ) + 2) * fairReturn (n+1) = (2 * (n : ℚ) + 1) * fairReturn n := by
  have h : ((n : ℚ) + 1) * ((n+1).centralBinom : ℚ) =
      2 * (2 * (n : ℚ) + 1) * (n.centralBinom : ℚ) := by
    exact_mod_cast Nat.succ_mul_centralBinom_succ n
  unfold fairReturn
  rw [pow_succ]
  field_simp
  nlinarith

end OPH.MamenasVisser.ClockReturnField
