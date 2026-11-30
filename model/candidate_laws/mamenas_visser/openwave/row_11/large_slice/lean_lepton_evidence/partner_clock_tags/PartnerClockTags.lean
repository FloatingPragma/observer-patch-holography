import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Real.Basic

namespace OPH.MamenasVisser.PartnerClockTags

/-- In an accepted comparison branch whose two readings factor, each
nonempty neutral bin recovers the same marked-partner line law. -/
theorem conditioned_line (tag line : ℝ) (nonzero : tag ≠ 0) :
    (tag * line) / tag = line := by
  rw [mul_comm, mul_div_cancel_right₀ _ nonzero]

/-- Pooling factorized histories weights the same reference line law by
the accepted-tag rates. The resulting mixtures need not agree. -/
theorem pooled_law {ι : Type*} (dates : Finset ι) (tag line observed : ι → ℝ)
    (pointwise : ∀ i ∈ dates, observed i = tag i * line i) :
    ∑ i ∈ dates, observed i = ∑ i ∈ dates, tag i * line i := by
  exact Finset.sum_congr rfl pointwise

end OPH.MamenasVisser.PartnerClockTags
