import EventAlgebra.NativePublicEventGrammar

/-!
# Phase offsets invisible in committed seam records

The registered primitive has a Kraus branch `K = W Pₖ` for each announced
sector. Multiplying this branch by a unit scalar preserves its complete
output operator. A finite experiment may choose the next service, its
contrast, or a final detector from the outcome history. The native public
event grammar includes these finite decision trees and all refusal leaves.
The theorem also covers coarse records formed by summing leaves. It concerns
classical branches. Coherent control of a service against an idle arm is a
different instrument.
-/

namespace MamenasVisser.BranchPhase

open Matrix EventAlgebra.NativePublicEventGrammar

noncomputable section

abbrev Phase := {z : ℂ // z * star z = 1}

/-- An independent phase choice for each label at each node in an experiment. -/
def Phases {d : ℕ} : Program d → Type
  | .halt => Unit
  | .step m _ _ next => (Fin m → Phase) × ((i : Fin m) → Phases (next i))

theorem branch_phase_cancel {d : ℕ} (K X : Mat d) (z : Phase) :
    ((z : ℂ) • K) * X * ((z : ℂ) • K)ᴴ = K * X * Kᴴ := by
  rw [conjTranspose_smul, smul_mul_assoc, smul_mul_assoc, mul_smul_comm, smul_smul,
    z.property, one_smul]

/-- Unnormalized output at a leaf, applying the rephased instrument in time order. -/
def carried {d : ℕ} : (p : Program d) → Phases p → Record p → Mat d → Mat d
  | .halt, _, _, X => X
  | .step _ K _ next, z, ⟨i, r⟩, X =>
      let L := ((z.1 i : Phase) : ℂ) • K i
      carried (next i) (z.2 i) r (L * X * Lᴴ)

theorem every_leaf {d : ℕ} (p : Program d) (z : Phases p) (r : Record p) (X : Mat d) :
    carried p z r X = branch p r * X * (branch p r)ᴴ := by
  induction p generalizing X with
  | halt => simp [carried, branch]
  | step m K h next ih =>
    obtain ⟨i, tail⟩ := r
    simp only [carried, branch]
    rw [branch_phase_cancel, ih]
    simp only [conjTranspose_mul, Matrix.mul_assoc]

/-- Every event selected from these records has the original Born weight. -/
theorem every_record_event {d : ℕ} (p : Program d) (z : Phases p)
    (X : Mat d) (S : Finset (Record p)) :
    (∑ r ∈ S, (Matrix.trace (carried p z r X)).re) = eventWeight p X S := by
  simp only [every_leaf, eventWeight, weight]

end
end MamenasVisser.BranchPhase
