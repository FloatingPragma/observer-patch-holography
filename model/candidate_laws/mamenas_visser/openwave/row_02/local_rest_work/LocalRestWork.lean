import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

namespace OPH.MamenasVisser.LocalRestWork

abbrev Loads := Bool × Bool

def connected (w : Loads → ℝ) : ℝ :=
  w (true, true) - w (true, false) - w (false, true) + w (false, false)

/-- A witness that a ledger term uses, at most, one source's load. A fixed
reference can depend on either coordinate trivially. -/
def OneSource (w : Loads → ℝ) : Prop :=
  (∃ a : Bool → ℝ, ∀ p, w p = a p.1) ∨
  (∃ b : Bool → ℝ, ∀ p, w p = b p.2)

theorem one_source_connected (w : Loads → ℝ) (support : OneSource w) :
    connected w = 0 := by
  rcases support with ⟨a, onlyA⟩ | ⟨b, onlyB⟩
  · simp only [connected, onlyA]
    ring
  · simp only [connected, onlyB]
    ring

/-- For a complete work decomposition, a zero, bounded or independently
local residual is enough. The arbitrary local reference terms are included
in the quantified finite sum. -/
theorem measured_terms_and_residual {ι : Type*} (terms : Finset ι)
    (localWork : ι → Loads → ℝ) (fullWork residual : Loads → ℝ)
    (support : ∀ i ∈ terms, OneSource (localWork i))
    (ledger : ∀ p, fullWork p = (∑ i ∈ terms, localWork i p) + residual p) :
    connected fullWork = connected residual := by
  have sum_zero : ∑ i ∈ terms, connected (localWork i) = 0 :=
    Finset.sum_eq_zero fun i hi => one_source_connected _ (support i hi)
  simp only [connected, ledger] at *
  rw [Finset.sum_add_distrib] at sum_zero
  simp only [Finset.sum_sub_distrib] at sum_zero
  linarith

theorem residual_bound (residual : Loads → ℝ) (ε : ℝ)
    (finite : ∀ p, |residual p| ≤ ε) :
    |connected residual| ≤ 4 * ε := by
  have c00 := abs_le.mp (finite (false, false))
  have c10 := abs_le.mp (finite (true, false))
  have c01 := abs_le.mp (finite (false, true))
  have c11 := abs_le.mp (finite (true, true))
  unfold connected
  exact abs_le.mpr ⟨by linarith, by linarith⟩

/-- The offset that first appears at load two is outside the class of
finite sums of separately supported terms on the four preparations. -/
theorem pair_term_needs_joint_support (offset : ℝ)
    (nonzero : offset ≠ 0) (w : Loads → ℝ)
    (effect : ∀ p, w p = if p.1 && p.2 then offset else 0) :
    ¬ OneSource w := by
  intro support
  have zero := one_source_connected w support
  simp [connected, effect] at zero
  exact nonzero zero

/-- If the two physical single-source increments agree, the exact blank
and one-source scale transports to the pair once connected complete work
has been established. -/
theorem twice_anchor (fullWork : Loads → ℝ) (anchor : ℝ)
    (single : fullWork (true, false) - fullWork (false, false) = anchor)
    (same_single : fullWork (false, true) = fullWork (true, false))
    (additive : connected fullWork = 0) :
    fullWork (true, true) - fullWork (false, false) = 2 * anchor := by
  unfold connected at additive
  linarith

end OPH.MamenasVisser.LocalRestWork
