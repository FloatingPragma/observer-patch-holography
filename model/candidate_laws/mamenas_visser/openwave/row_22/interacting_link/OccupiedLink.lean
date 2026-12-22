import Mathlib.Data.Complex.Basic
import Mathlib.Tactic

namespace OPH.MamenasVisser.OccupiedLink

/-- The held gateway has a null turn. The near stock has no upper rung.
On the cold receiver's upper rung the stay at the cold contact is absent.
Only the double exchange contributes, with the two recorded signs. The
incoming coefficients may carry arbitrary home and spectator indices. -/
theorem upper_receiver_amplitude (a b : Fin 3 → ℂ) (m : Fin 3)
    (gatewaySign receiverSign turnPhase : ℂ) (limited : b 2 = 0) :
    receiverSign / 2 * turnPhase *
        ((a m * b 2 + gatewaySign * a 2 * b m) / 2) =
      turnPhase * (gatewaySign * receiverSign / 4) * (a 2 * b m) := by
  simp [limited]
  ring

/-- The same local spectrum commutes with exchanging its two stocks.
The clock witness counts the receiver's increase when the near stock loses it. -/
theorem exchange_ledger (energy : Fin 3 → ℝ) (near receiver : Fin 3) :
    energy near + energy receiver = energy receiver + energy near := add_comm _ _

/-- Effects confined to the local stock have identical outcome weights when
the two arms have equal local marginals. Remote pairing information needs a
joint read even if both arms share its work receiver. -/
theorem fixed_local_marginal {n : ℕ} (a b : Fin 3 → Fin 3 → Fin n → ℂ)
    (effect : Fin 3 → Fin 3 → ℂ)
    (same : ∀ i j, (∑ k, a i j k) = ∑ k, b i j k) :
    (∑ i, ∑ j, (∑ k, a i j k) * effect i j) =
      ∑ i, ∑ j, (∑ k, b i j k) * effect i j := by
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  exact congrArg (fun x => x * effect i j) (same i j)

end OPH.MamenasVisser.OccupiedLink
