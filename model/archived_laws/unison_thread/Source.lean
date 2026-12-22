import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Group.Action.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-!
Restrictions on candidate descriptions of observer records.
An additive scalar stock assigns the same function of load at each
home. A link current below has only one frame-dependent input.
Additional storage, interactions, port frames and transported hands
can change the hypotheses.
-/

namespace Thread.Source

set_option autoImplicit false

section Stock

variable {f : Fin 3 → ℝ}

/-- Conservation across the recorded 02 → 11 contact leaves only a
constant per home and a multiple of the signed discrepancy. -/
theorem stockAffine (balance : f 0 + f 2 = f 1 + f 1) :
    ∃ a b : ℝ, ∀ n : Fin 3, f n = a + b * ((n.val : ℝ) - 1) := by
  refine ⟨f 1, f 2 - f 1, ?_⟩
  intro n
  have cases : n = 0 ∨ n = 1 ∨ n = 2 := by omega
  rcases cases with rfl | rfl | rfl <;> norm_num
  linarith

/-- The even excess above a single is the mean of the excesses of
a vacancy and a double. Its magnitude costs twice as much in the
two-home balance. -/
theorem evenBound {δ : ℝ} (budget : |f 0 + f 2 - (f 1 + f 1)| ≤ δ) :
    |((f 0 - f 1) + (f 2 - f 1)) / 2| ≤ δ / 2 := by
  rw [abs_le] at budget ⊢
  constructor <;> linarith

/-- If both kinds carry the same excess, exact conservation forces
it to vanish, ruling out a common positive excess. -/
theorem noEvenExcess (balance : f 0 + f 2 = f 1 + f 1) (even : f 0 = f 2) :
    f 0 - f 1 = 0 ∧ f 2 - f 1 = 0 := by
  constructor <;> linarith

end Stock

section Link

variable {G V : Type*} [Group G] [MulAction G V] {J : G → V}

/-- With scalar settings fixed, changing only the recipient frame
can turn any single link into any other, leaving the sender's answer
unchanged. -/
theorem linkIndependent
    (cov : ∀ h g U : G, J (h * U * g⁻¹) = g • J U) (U W : G) :
    J U = J W := by
  simpa [mul_assoc] using cov (U * W⁻¹) 1 W

/-- The same response must be fixed by every sender transformation.
The action on the output can be arbitrary. -/
theorem senderInvariant
    (cov : ∀ h g U : G, J (h * U * g⁻¹) = g • J U) (g U : G) :
    g • J U = J U := by
  rw [← cov 1 g U]
  exact linkIndependent cov _ _

end Link

/-- Final scalar step of the sharp transfer bound in EXCHANGE.md.
The inputs are the two mixture errors, the three exchange contrasts
and the bounds on their off-diagonal matrix elements. The instrument
and balanced-input arguments establishing these premises are on paper. -/
theorem transferErrorBudget
    {e ratio u v pr pq qr x y z : ℝ}
    (hr : 0 ≤ ratio) (hu : |u| ≤ e) (hv : |v + 1 / 2| ≤ e)
    (mix : 4 * (u - v) = pr + pq + qr)
    (hp : |pr| ≤ 2 * ratio * x)
    (hq : |pq| ≤ 2 * ratio * y)
    (hk : |qr| ≤ 2 * ratio * z)
    (hx : x ≤ 8 * e) (hy : y ≤ 2 * e) (hz : z ≤ 2 * e) :
    1 ≤ (4 + 12 * ratio) * e := by
  have hp' := (abs_le.mp hp).2
  have hq' := (abs_le.mp hq).2
  have hk' := (abs_le.mp hk).2
  have hu' := (abs_le.mp hu).1
  have hv' := (abs_le.mp hv).2
  linarith [mul_le_mul_of_nonneg_left hx hr,
            mul_le_mul_of_nonneg_left hy hr, mul_le_mul_of_nonneg_left hz hr]

assert_no_sorry stockAffine
assert_no_sorry evenBound
assert_no_sorry noEvenExcess
assert_no_sorry linkIndependent
assert_no_sorry senderInvariant
assert_no_sorry transferErrorBudget

#print axioms stockAffine
#print axioms evenBound
#print axioms noEvenExcess
#print axioms linkIndependent
#print axioms senderInvariant
#print axioms transferErrorBudget

end Thread.Source
