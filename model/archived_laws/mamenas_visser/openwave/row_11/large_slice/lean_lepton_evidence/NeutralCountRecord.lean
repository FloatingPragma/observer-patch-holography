import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.NeutralCountRecord

/-- At a fixed public total, retaining the padding count determines the
number of minus signs among the two live comparisons. -/
theorem signal_count_from_side_record {first second pad total : ℕ}
    (hFirst : first + pad = total) (hSecond : second + pad = total) :
    first = second := by omega

/-- Hence different live counts cannot share both the public total and an
independently retained padding count. -/
theorem distinct_side_record {first second pad₁ pad₂ total : ℕ}
    (hFirst : first + pad₁ = total) (hSecond : second + pad₂ = total)
    (different : first ≠ second) : pad₁ ≠ pad₂ := by
  intro same
  exact different (signal_count_from_side_record hFirst (same ▸ hSecond))

/-- When the padding returns coherently to the same reference, the
two weighted receiver amplitudes retain their full cross term. -/
theorem shared_record_cross_term (a b : ℂ) :
    Complex.normSq (a+b) - Complex.normSq a - Complex.normSq b =
      2 * (a * star b).re := by
  simp [Complex.normSq_apply, Complex.mul_re]
  ring

end OPH.MamenasVisser.NeutralCountRecord
