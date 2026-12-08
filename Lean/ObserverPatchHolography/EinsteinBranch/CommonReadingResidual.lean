import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# One common reading against two responses

WHAT IS PROVED.  For real numbers `x`, `s₀` and `s₁`,
`|s₁ - s₀| / 2 ≤ max |x - s₀| |x - s₁|` (`common_reading_residual`).  One
reading shared by two preparations misses at least one of their two responses
by at least half the gap between them.  The proof is the triangle inequality.

USE.  Take two preparations with entropy responses `s₀` and `s₁` and a ruler
that gives both of them the same reading `x`.  A stationarity condition that
asks both preparations to move that one reading leaves a residual of at least
`|s₁ - s₀| / 2` on one of them.  The fixed-volume stationarity tests themselves
are in `ObserverPatchHolography.EinsteinBranch.StationarityReadout`.

DECLARED INPUTS.  The two responses and the common reading enter as real
numbers.  That a ruler reads the same for two preparations is a property of the
instrument and of the law under test; the module proves no such property.

Axiom audit.  The module adds no axiom and uses no native decision procedure.
The audit line at the end of the file shows at most `propext`,
`Classical.choice` and `Quot.sound`.
-/

namespace OPH.EinsteinBranch.CommonReadingResidual

/-- **Common reading residual.**  One reading `x` shared by two preparations
with responses `s₀` and `s₁` misses at least one of them by at least half the
gap between them: `|s₁ - s₀| / 2 ≤ max |x - s₀| |x - s₁|`. -/
theorem common_reading_residual (x s₀ s₁ : ℝ) :
    |s₁ - s₀| / 2 ≤ max |x - s₀| |x - s₁| := by
  have h : |s₁ - s₀| ≤ |x - s₀| + |x - s₁| := calc
    |s₁ - s₀| = |(x - s₀) - (x - s₁)| := by congr 1; ring
    _ ≤ |x - s₀| + |x - s₁| := abs_sub _ _
  have h0 := le_max_left |x - s₀| |x - s₁|
  have h1 := le_max_right |x - s₀| |x - s₁|
  linarith

assert_no_sorry common_reading_residual
#print axioms common_reading_residual

end OPH.EinsteinBranch.CommonReadingResidual
