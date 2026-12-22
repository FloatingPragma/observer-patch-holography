import Mathlib.Data.Real.Basic
import Mathlib.Data.Fintype.Fin
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.GatewayPairField

/-- Every zero-boundary flow on the enrolled owner ring has a single
oriented gateway coefficient. The endpoint balances even suffice
with the redundant sixth balance omitted. -/
theorem gateway_flow_constant {α : Type*} (flow : Fin 6 → α)
    (balance : ∀ i : Fin 5, flow i.castSucc = flow i.succ) :
    ∀ i j, flow i = flow j := by
  have h₁ : flow 0 = flow 1 := balance 0
  have h₂ : flow 1 = flow 2 := balance 1
  have h₃ : flow 2 = flow 3 := balance 2
  have h₄ : flow 3 = flow 4 := balance 3
  have h₅ : flow 4 = flow 5 := balance 4
  have same (i : Fin 6) : flow i = flow 0 := by
    fin_cases i
    · rfl
    · exact h₁.symm
    · exact (h₁.trans h₂).symm
    · exact (h₁.trans (h₂.trans h₃)).symm
    · exact (h₁.trans (h₂.trans (h₃.trans h₄))).symm
    · exact (h₁.trans (h₂.trans (h₃.trans (h₄.trans h₅)))).symm
  exact fun i j => (same i).trans (same j).symm

/-- Pairing two curls keeps both within-owner quadratic terms and
adds only two reciprocal off-diagonal terms. -/
theorem paired_minus_split (sourceA sourceB testA testB : ℝ) :
    (sourceA + sourceB) * (testA + testB) / 2 -
      (sourceA * testA / 2 + sourceB * testB / 2) =
    (sourceA * testB + sourceB * testA) / 2 := by ring

end OPH.MamenasVisser.GatewayPairField
