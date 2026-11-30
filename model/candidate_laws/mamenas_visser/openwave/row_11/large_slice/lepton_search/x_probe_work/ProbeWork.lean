import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.XProbeWork

/-- A native hold that preserves each word commutes with every independently
read word phase, including opposite probe kicks. -/
theorem native_hold_commutes {Word : Type*}
    (hold : Word → Word → ℂ) (phase : Word → ℂ)
    (separate : ∀ i j, i ≠ j → hold i j = 0) (i j : Word) :
    phase i * hold i j = hold i j * phase j := by
  by_cases same : i = j
  · subst j
    exact mul_comm _ _
  · simp [separate i j same]

/-- A directed finite shift reads the relative phase of each adjacent pair.
This requires the phase relation only on the nonzero detector entries. -/
theorem directed_phase {Word : Type*} (read : Word → Word → ℂ)
    (phase : Word → ℂ) (kick : ℂ)
    (adjacent : ∀ i j, read i j ≠ 0 → phase j = kick * phase i)
    (i j : Word) :
    read i j * phase j = kick * (phase i * read i j) := by
  by_cases kept : read i j = 0
  · simp [kept]
  · rw [adjacent i j kept]
    ring

/-- Subtracting the initial rung and adding the final rung leaves the native
hold pointer undisturbed when the local booked generator retains its rung. -/
theorem native_pointer_returns (initial final pointer : ℤ) (hold : initial = final) :
    pointer - initial + final = pointer := by
  rw [hold, sub_add_cancel]

/-- The separately measured apparatus debit exactly pays the signed probe
gain when the calibrated joint lift preserves the total rung. -/
theorem store_funds_probe (beforeProbe afterProbe beforeStore afterStore : ℤ)
    (paid : beforeProbe + beforeStore = afterProbe + afterStore) :
    (beforeStore - afterStore) = (afterProbe - beforeProbe) := by
  omega

/-- The measured probe gain and store debit cancel in the prepared ledger.
Any material increment on this same conserved ledger must then vanish. -/
theorem no_residual_on_paid_ledger (material probe store : ℝ)
    (ledger : material + probe - store = 0) (paid : probe = store) :
    material = 0 := by
  linarith

end OPH.MamenasVisser.XProbeWork
