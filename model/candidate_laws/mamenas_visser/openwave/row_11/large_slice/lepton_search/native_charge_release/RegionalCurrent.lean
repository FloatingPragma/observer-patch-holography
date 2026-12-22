import Mathlib.Data.Real.Basic

namespace NativeChargeRelease

/-- A fixed pair of local services admits a stationary reference at each owner.
    Testing its additive balance on independent preparations bounds each current. -/
theorem region_bound {A B : Type*} (l : A → ℝ) (r : B → ℝ)
    (a : A) (b : B) (hl : l a = 0) (hr : r b = 0) (ε : ℝ)
    (closed : ∀ i j, |l i + r j| ≤ ε) :
    (∀ i, |l i| ≤ ε) ∧ (∀ j, |r j| ≤ ε) := by
  constructor
  · intro i
    simpa [hr] using closed i b
  · intro j
    simpa [hl] using closed a j

theorem region_exact {A B : Type*} (l : A → ℝ) (r : B → ℝ)
    (a : A) (b : B) (hl : l a = 0) (hr : r b = 0)
    (closed : ∀ i j, l i + r j = 0) :
    (∀ i, l i = 0) ∧ (∀ j, r j = 0) := by
  constructor
  · intro i
    simpa [hr] using closed i b
  · intro j
    simpa [hl] using closed a j

end NativeChargeRelease
