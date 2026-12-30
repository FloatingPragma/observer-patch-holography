import Std

/-! The colour-scalar cube-root comparison on the five-level exterior code.
    This finite implication assumes a calibrated cube and phase transfer.
    It does not derive either from the repair law. -/
namespace OPH.NineReadings

/-- Units are ninths of a turn. Colour has multiplicity three. -/
def calibrated (c u d : Fin 9) : Prop :=
  (3*c.val)%9 = 3 ∧ (3*u.val)%9 = 0 ∧ (3*d.val)%9 = 0 ∧
  (3*c.val + u.val + d.val)%9 = 0

instance (c u d : Fin 9) : Decidable (calibrated c u d) := by
  unfold calibrated
  infer_instance

def seen (c u d : Fin 9) (j : Nat) : Prop :=
  ∃ a : Fin 4, ∃ b e : Fin 2, (a.val*c.val + b.val*u.val + e.val*d.val)%9 = j

instance (c u d : Fin 9) (j : Nat) : Decidable (seen c u d j) := by
  unfold seen
  infer_instance

set_option maxRecDepth 10000 in
set_option maxHeartbeats 2000000 in
/-- Just the three lifts of the same nonzero coarse reading suffice. -/
theorem sameCoarse :
    ∀ c u d : Fin 9, calibrated c u d →
      ((seen c u d 1 ∧ seen c u d 4 ∧ seen c u d 7) ↔
       (u.val = 3 ∧ d.val = 3)) := by decide

set_option maxRecDepth 10000 in
set_option maxHeartbeats 2000000 in
/-- Sufficiency on the exterior code, including conjugate patterns. -/
theorem allNine :
    ∀ c u d : Fin 9, calibrated c u d →
      ((∀ j : Fin 9, seen c u d j.val) ↔ (u.val = 3 ∧ d.val = 3)) := by decide

/-- The electric multiplicities in units of one third. -/
theorem electric_range (a : Fin 4) (e : Fin 2) :
    -3 ≤ (a.val : Int) - 3 * e.val ∧ (a.val : Int) - 3 * e.val ≤ 3 := by
  omega

end OPH.NineReadings
