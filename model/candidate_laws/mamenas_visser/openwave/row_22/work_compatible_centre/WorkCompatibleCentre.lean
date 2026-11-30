import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.WorkCompatibleCentre

/-- Each logical limb visits the same two local input rungs at each
endpoint. When all the sharp debits vanish, their amplitudes agree. -/
theorem complementary_amplitude (u₀ u₁ v₀ v₁ : ℂ) :
    (u₀ * v₁) * (u₁ * v₀) = (u₁ * v₀) * (u₀ * v₁) := by
  ring

/-- A zero battery debit selects a diagonal transition. -/
theorem zero_debit_diagonal (initial final debit : ℤ)
    (balance : final - initial = debit) (ready : debit = 0) : final = initial := by
  omega

/-- The corresponding zero-debit amplitude of the adjoint echo is
conjugate. Its modulus is the same on every supported logical limb. -/
theorem adjacent_split_adjoint (first second : ℂ) :
    star first * star second = star (second * first) := by
  simp [mul_comm]

/-- A common nonzero forward amplitude is a scalar relative to its
conjugate reference on the two-dimensional ready code. -/
theorem common_ready_phase (a x y : ℂ) (next : star a ≠ 0) :
    (a * x, a * y) =
      ((a / star a) * (star a * x), (a / star a) * (star a * y)) := by
  have cancel : (a / star a) * star a = a := by
    exact div_mul_cancel₀ a next
  simp only [← mul_assoc, cancel]

theorem common_ready_unit (a : ℂ) (nonzero : a ≠ 0) :
    Complex.normSq (a / star a) = 1 := by
  rw [Complex.normSq_div]
  change Complex.normSq a / Complex.normSq ((starRingEnd ℂ) a) = 1
  rw [Complex.normSq_conj, div_self (ne_of_gt (Complex.normSq_pos.mpr nonzero))]

end OPH.MamenasVisser.WorkCompatibleCentre
