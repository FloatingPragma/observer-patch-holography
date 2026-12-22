import Mathlib

namespace FormedSourceWork

/-- Equal exterior rung populations in a normalized three-rung source read
give exactly one unit of mean energy above the cold reference. -/
theorem mean_rung_of_equal_ends (low mid high : ℚ)
    (total : low + mid + high = 1) (ends : low = high) :
    mid + 2 * high = 1 := by
  linarith

/-- The two isolated reserve balances rule out corrected work at any endpoint
of the ordinary product turn. Summing these records covers an entire path. -/
theorem no_native_work {n : ℕ}
    (before after initialReserve finalReserve : Fin n → ℤ)
    (balance : ∀ i, after i + finalReserve i = before i + initialReserve i) :
    (∑ i, (after i - before i - (initialReserve i - finalReserve i))) = 0 := by
  apply Finset.sum_eq_zero
  intro i _
  have h := balance i
  omega

/-- With a matched rung chart and a cold downstream path, the mean delivered
work is the observed input excess times the probability of material arrival. -/
theorem routed_mean (arrival mid high : ℚ) :
    arrival * mid + 2 * (arrival * high) = arrival * (mid + 2 * high) := by
  ring

end FormedSourceWork
