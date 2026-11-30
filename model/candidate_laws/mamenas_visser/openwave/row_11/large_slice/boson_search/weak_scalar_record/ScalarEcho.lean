import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.ScalarEcho

open scoped BigOperators

/-- Between the two balanced charge pulses, the two scalar couplers give
amplitudes in the same terminal record chart. Their difference enters the
opposite charge address after the inverse pulse. -/
theorem opposite_amplitude (left right : ℂ) :
    Complex.I * (left / 2) - Complex.I * (right / 2) =
      Complex.I * ((left - right) / 2) := by ring

/-- If both arms have the same coherent records, the inverse charge pulse
recovers the initial address. Conversely, a perfect charge echo requires
equality of the complete matched records on the tested preparation. -/
theorem perfect_echo_iff {Record : Type*} [Fintype Record] (left right : Record → ℂ) :
    (∑ r, Complex.normSq ((left r - right r) / 2)) = 0 ↔ left = right := by
  constructor
  · intro h
    have each := (Finset.sum_eq_zero_iff_of_nonneg
      (fun r _ ↦ Complex.normSq_nonneg ((left r - right r) / 2))).mp h
    funext r
    have zero := Complex.normSq_eq_zero.mp (each r (Finset.mem_univ r))
    exact sub_eq_zero.mp ((div_eq_zero_iff.mp zero).resolve_right (by norm_num))
  · intro h
    simp [h]

end OPH.MamenasVisser.ScalarEcho
