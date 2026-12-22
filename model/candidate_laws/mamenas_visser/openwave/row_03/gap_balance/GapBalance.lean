import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.GapBalance

/-- A matrix element of a commuting instrument obeys this scalar commutator
equation in an energy eigenbasis. A detected transition forces equal totals. -/
theorem balance_of_nonzero_entry {c a u w₀ w₁ : ℝ} {v : ℂ} (seen : v ≠ 0)
    (commutes : (((c+u+w₁-(2*a+w₀) : ℝ) : ℂ)) * v = 0) :
    2*a+w₀ = c+u+w₁ := by
  have eq₀ := (mul_eq_zero.mp commutes).resolve_right seen
  have real_eq := Complex.ofReal_eq_zero.mp eq₀
  linarith

/-- On a nonzero transition from two axial labels to one cold and one upper,
the two adjacent material gaps differ by the observed apparatus energy change. -/
theorem work_difference {c a u w₀ w₁ : ℝ}
    (balance : 2*a + w₀ = c + u + w₁) :
    (a-c) - (u-a) = w₁-w₀ := by linarith

theorem equal_gaps_at_zero_work {c a u w₀ w₁ : ℝ}
    (balance : 2*a + w₀ = c + u + w₁) (same : w₀ = w₁) :
    a-c = u-a := by linarith

theorem work_resolution {c a u w₀ w₁ η : ℝ}
    (balance : 2*a + w₀ = c + u + w₁) (bound : |w₁-w₀| ≤ η) :
    |(a-c)-(u-a)| ≤ η := by rw [work_difference balance]; exact bound

/-- p is axial weight. The real source has equal measured circular weights q.
The complete, unfiltered mean excess reduces to the independently known upper gap. -/
theorem raw_mean_once_balanced {p q c a u : ℝ}
    (normalized : p + 2*q = 1) (gaps : a-c = u-a) :
    p*(a-c) + q*(u-c) = u-a := by
  calc
    p*(a-c) + q*(u-c) = (p+2*q)*(u-a) := by
      rw [show u-c = (u-a)+(a-c) by ring, gaps]
      ring
    _ = u-a := by rw [normalized, one_mul]

theorem raw_shift (p q c a u shift : ℝ) :
    p*(a+shift-c) + q*(u+shift-c) - (p*(a-c) + q*(u-c)) = (p+q)*shift := by ring

theorem raw_error_from_measured_work {p q c a u w₀ w₁ : ℝ}
    (normalized : p + 2*q = 1) (balance : 2*a+w₀=c+u+w₁) :
    p*(a-c) + q*(u-c) - (u-a) = (p+q)*(w₁-w₀) := by
  have h := work_difference balance
  rw [← h]
  linear_combination (u-a) * normalized

/-- The optical pointer calibration uses 21,504 copies of a chart frequency π/2. -/
theorem optical_pointer_unit (x : ℝ) : 21504*(x/2) = 2*x*64*84 := by ring

/-- Four endpoint labels include the helpers. Their complete energy identity
holds under every assignment to the three slots. -/
theorem helpers_exchange (c a u : ℝ) :
    (a+u)+(a+c) = (u+a)+(c+a) := by ring

/-- When the two material gaps are unequal the compensating work is a whole rung.
The upper–axial difference remains the independently measured g in both cases. -/
theorem lifted_pair (g t : ℝ) :
    ((2*g+t)-(g+t) = g) ∧
      (2*(g+t) - ((2*g+t)+0) = t) ∧
      (2*(2*g+t) - 2*(g+t) = 2*g) := by
  constructor
  · ring
  constructor <;> ring

/-- Under a stationary preparation with two different energy blocks, positivity
of the opposite-label 2-by-2 block bounds twice the aligned real coherence z by
its trace. Any mass on other outcomes can only decrease the singlet overlap.
This elementary final step includes mixed outputs and success-conditioned arms. -/
theorem split_fidelity_ceiling {p₀ p₁ p₂ z fidelity : ℝ}
    (axial_nonneg : 0 ≤ p₀) (trace_bound : p₀+p₁+p₂ ≤ 1)
    (coherence : 2*z ≤ p₁+p₂) (readout : 3*fidelity = p₀+p₁+p₂+2*z) :
    fidelity ≤ 2/3 := by linarith

end OPH.MamenasVisser.GapBalance
