import Mathlib

namespace LiveComparisonSpecimen

/-- Expanding the two signed SWAP branches and pooling them cancels both
cross terms. Including the projector factors gives the half-coin channel. -/
theorem forget_native_sign {A : Type*} [Ring A] (swap material : A) :
    (1 + swap) * material * (1 + swap) +
      (1 - swap) * material * (1 - swap) =
        2 * (material + swap * material * swap) := by
  noncomm_ring

/-- Averaging the material and its exchange makes the output invariant under
another exchange. The common normalization can be applied after this identity. -/
theorem pooled_material_invariant {A : Type*} [Ring A] (swap material : A)
    (involution : swap * swap = 1) :
    swap * (material + swap * material * swap) * swap =
      material + swap * material * swap := by
  have twice : swap * (swap * material * swap) * swap = material := calc
    _ = (swap * swap) * material * (swap * swap) := by noncomm_ring
    _ = _ := by simp [involution]
  rw [mul_add, add_mul, twice, add_comm]

/-- A comparison read that reverses under exchange gives zero on
exchange-invariant material for an exchange-invariant trace. -/
theorem swap_odd_read_zero {A : Type*} [Ring A] (readout : A →+ ℚ)
    (swap current material : A) (involution : swap * swap = 1)
    (traceInvariant : ∀ a, readout (swap * a * swap) = readout a)
    (currentOdd : swap * current * swap = -current)
    (materialEven : swap * material * swap = material) :
    readout (current * material) = 0 := by
  have conjugateProduct :
      swap * (current * material) * swap =
        (swap * current * swap) * (swap * material * swap) := calc
    _ = swap * current * (swap * swap) * material * swap := by
      rw [involution, mul_one]
      noncomm_ring
    _ = _ := by noncomm_ring
  have goesNegative : readout (current * material) = -readout (current * material) := calc
    _ = readout (swap * (current * material) * swap) := (traceInvariant _).symm
    _ = _ := by rw [conjugateProduct, currentOdd, materialEven, neg_mul, map_neg]
  linarith

/-- A positive-band receiver divides the weighted signed quadrature
by the separately read admission probability. The transport weight
changes the fraction of accepted trials and preserves the conditional read. -/
theorem conditional_material_phase (weight signed admitted : ℚ)
    (weightNonzero : weight ≠ 0) (admittedNonzero : admitted ≠ 0) :
    (weight * signed) / (weight * admitted) = signed / admitted := by
  field_simp

/-- A marked specimen carrying its measured local energy and a cold
partner give the same source debit and pickup credit after exchange. -/
theorem exchange_work_balance (meanEnergy weight : ℚ) :
    meanEnergy - (1 - weight) * meanEnergy = weight * meanEnergy := by
  ring

end LiveComparisonSpecimen
