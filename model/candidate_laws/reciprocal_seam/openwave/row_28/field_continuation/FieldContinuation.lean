import Mathlib.Tactic
import Mathlib.Logic.Function.Iterate
import Mathlib.Algebra.Group.Hom.Defs

/-! Record implication used by the Level 202 three-face certificate.
The operator, invariant and calibrated readout bounds are supplied by
exact incidence arithmetic on that aperture. The step index is not time
and the claim does not attach the recovered record to a proper horizon. -/

namespace OPH.OW28.FieldContinuation

open Function

theorem keep_energy {V : Type*} (step : V → V) (energy : V → ℚ)
    (hInv : ∀ z, energy (step z) = energy z) (z : V) (n : ℕ) :
    energy ((step^[n]) z) = energy z := by
  induction n with
  | zero => rfl
  | succ n hn => rw [iterate_succ_apply', hInv, hn]

/-- If a small local comparison throughout one block would force low
invariant contrast energy, initial separation survives every checkpoint. -/
theorem read_separation_at_every_checkpoint {V : Type*} {width : ℕ}
    (step : V → V) (energy : V → ℚ) (checkpoint : V → Fin width → ℚ)
    (gap bound : ℚ) (z : V)
    (hInv : ∀ v, energy (step v) = energy v)
    (hSmall : ∀ v, (∀ i, |checkpoint v i| ≤ gap) → energy v ≤ bound)
    (hSep : bound < energy z) :
    ∀ n : ℕ, ∃ i : Fin width, gap < |checkpoint ((step^[n]) z) i| := by
  intro n
  by_contra hNone
  have hAll : ∀ i, |checkpoint ((step^[n]) z) i| ≤ gap :=
    fun i => le_of_not_gt fun h => hNone ⟨i, h⟩
  have hBound := hSmall _ hAll
  rw [keep_energy step energy hInv] at hBound
  exact hSep.not_ge hBound

/-- Invertible continuation and an injective window exclude an exact
late-read alias for distinct initial contrast preparations. -/
theorem reads_differ_at_every_checkpoint {V R : Type*}
    (step : V → V) (checkpoint : V → R) (x y : V)
    (hStep : Injective step) (hRead : Injective checkpoint) (hDiff : x ≠ y) :
    ∀ n : ℕ, checkpoint ((step^[n]) x) ≠ checkpoint ((step^[n]) y) := by
  intro n hEq
  exact hDiff ((hStep.iterate n) (hRead hEq))

/-- A launch adds the same native contrast to whatever parked reading has
already evolved. Linearity cancels this background at every later step. -/
theorem parked_readback {V : Type*} [AddCommGroup V]
    (step : V →+ V) (written parked : V) (n : ℕ) :
    ((step : V → V)^[n]) (written + parked) - ((step : V → V)^[n]) parked =
      ((step : V → V)^[n]) written := by
  have h (t : ℕ) : ((step : V → V)^[t]) (written + parked) =
      ((step : V → V)^[t]) written + ((step : V → V)^[t]) parked := by
    induction t with
    | zero => rfl
    | succ t ih => simp only [iterate_succ_apply', ih, map_add]
  rw [h, add_sub_cancel_right]

#print axioms read_separation_at_every_checkpoint
#print axioms reads_differ_at_every_checkpoint
#print axioms parked_readback

end OPH.OW28.FieldContinuation
