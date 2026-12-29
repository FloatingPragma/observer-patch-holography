import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

/-! One calibrated inclusive run on an independently enrolled candidate. Each
other at-or-below-cutoff unit-charge Dirac species contributes at least `f`.
`budget` includes the tagged species separately and all other contributions
are nonnegative. A strict upper bound then excludes any second such species. -/

namespace InclusiveLightest

theorem unique_below {ι : Type*} (candidate : ι) (mass weight : ι → ℝ)
    {M f tagLo upper : ℝ}
    (enrolled : mass candidate ≤ M) (tag : tagLo ≤ weight candidate)
    (envelope : ∀ i, mass i ≤ M → f ≤ weight i)
    (budget : ∀ i, i ≠ candidate → weight candidate + weight i ≤ upper)
    (small : upper < tagLo + f) :
    mass candidate ≤ M ∧ ∀ i, i ≠ candidate → M < mass i := by
  refine ⟨enrolled, ?_⟩
  intro i hi
  by_contra! hm
  linarith only [small, budget i hi, envelope i hm, tag]

end InclusiveLightest
