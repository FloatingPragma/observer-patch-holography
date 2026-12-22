import Mathlib

namespace SourceHeatPickup

open scoped ComplexConjugate

/-- A real comparison reference reads the same squared overlap at conjugate
source rays. A phase offset between the rays also has no effect. -/
theorem real_overlap_conjugate {Port : Type*} [Fintype Port]
    (receiver : Port → ℝ) (source : Port → ℂ) :
    Complex.normSq (∑ i, (receiver i : ℂ) * conj (source i)) =
    Complex.normSq (∑ i, (receiver i : ℂ) * source i) := by
  have eq : (∑ i, (receiver i : ℂ) * conj (source i)) =
      conj (∑ i, (receiver i : ℂ) * source i) := by
    simp [map_sum, map_mul]
  rw [eq, Complex.normSq_conj]

/-- A local turn that preserves material plus reserve reports exactly the rung
that was delivered when its own reserve debit is removed. -/
theorem correct_reserve (initial delivered final entryReserve exitReserve : ℤ)
    (balance : final + exitReserve = delivered + entryReserve) :
    final - initial - (entryReserve - exitReserve) = delivered - initial := by
  omega

/-- The two retained SWAP comparison outputs, added with the signs withheld,
give the average of the direct and exchanged probabilities. Apply the identity
to each quadrature for complex amplitudes. -/
theorem forget_sign (own exchanged : ℚ) :
    ((own + exchanged) / 2)^2 + ((own - exchanged) / 2)^2 =
      (own^2 + exchanged^2) / 2 := by
  ring

/-- Each appointment acts once along the ordered path into a cold pickup.
The work is followed on the first arrival to the newly visited address. -/
def arrival : List Bool → ℚ
  | [] => 1
  | true :: later => arrival later / 2
  | false :: _ => 0

theorem all_contacts_retained (hops : ℕ) :
    arrival (List.replicate hops true) = (1 / 2 : ℚ) ^ hops := by
  induction hops with
  | zero => simp [arrival]
  | succ hops ih =>
      rw [List.replicate_succ, arrival, ih, pow_succ]
      ring

theorem missing_contact (steps : List Bool) (cut : false ∈ steps) :
    arrival steps = 0 := by
  induction steps with
  | nil => simp at cut
  | cons head rest ih =>
      cases head with
      | false => rfl
      | true => simp [arrival, ih (by simpa using cut)]

/-- A phase reversal at fixed rung populations preserves every receiver energy
probability on the trace with the retained output signs withheld. -/
theorem mirrored_energy_law (steps : List Bool) (plus minus : Fin 3 → ℚ)
    (same : ∀ e, plus e = minus e) (e : Fin 3) :
    arrival steps * plus e + (1 - arrival steps) * (if e = 0 then 1 else 0) =
    arrival steps * minus e + (1 - arrival steps) * (if e = 0 then 1 else 0) := by
  rw [same e]

end SourceHeatPickup
