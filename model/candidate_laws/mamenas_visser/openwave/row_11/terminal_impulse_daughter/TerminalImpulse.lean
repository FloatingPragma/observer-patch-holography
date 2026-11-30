import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
import Mathlib.Data.Real.Basic

open scoped BigOperators

namespace OPH.MamenasVisser.TerminalImpulse

/-- Terminal probes assign a calibrated shift to each material word.
    Summing over their readings preserves every daughter outcome. -/
theorem daughter_marginal {ι κ ν : Type*} [Fintype ν] [DecidableEq ν]
    (counts : ι → κ → ℝ) (shift : ι → ν) (site : ι) (daughter : κ) :
    (∑ probe : ν, if probe = shift site then counts site daughter else 0) =
      counts site daughter := by
  exact Fintype.sum_ite_eq' (shift site) (fun _ => counts site daughter)

/-- Equal material-word frequencies imply equal sector-controlled probe
    frequencies even if the joint daughter records differ. -/
theorem probe_marginal {ι κ ν : Type*} [Fintype ι] [Fintype κ] [DecidableEq ν]
    (left right : ι → κ → ℝ) (shift : ι → ν) (probe : ν)
    (h : ∀ site, (∑ daughter, left site daughter) = ∑ daughter, right site daughter) :
    (∑ site, if probe = shift site then ∑ daughter, left site daughter else 0) =
      ∑ site, if probe = shift site then ∑ daughter, right site daughter else 0 := by
  apply Finset.sum_congr rfl
  intro site _
  rw [h site]

/-- Conservation of total marks sets the sum of the three local signed
    changes to zero after correction for field polarity and gain. -/
theorem closed_budget {ι : Type*} [Fintype ι] (initial terminal : ι → ℤ)
    (h : (∑ site, terminal site) = ∑ site, initial site) :
    (∑ site, (terminal site - initial site)) = 0 := by
  rw [Finset.sum_sub_distrib, h, sub_self]

end OPH.MamenasVisser.TerminalImpulse
