import Mathlib.Data.Fin.Basic
import Lean.Elab.Tactic.Omega

namespace OPH.MamenasVisser.ElectronRoles

/-- Simultaneous lower and upper bounds certify the direction of the rate excess. -/
theorem resolved_direction {α : Type*} [LinearOrder α]
    {forward reverse lower upper : α}
    (hf : lower ≤ forward) (hr : reverse ≤ upper) (gap : upper < lower) :
    reverse < forward :=
  lt_of_lt_of_le (lt_of_le_of_lt hr gap) hf

/-- If the two measured arrows point upper → middle → terminal, every ranking
    on three positions respecting the arrows puts the terminal tag first. -/
theorem forced_ranks (terminal middle upper : Fin 3)
    (hlo : terminal < middle) (hhi : middle < upper) :
    terminal.val = 0 ∧ middle.val = 1 ∧ upper.val = 2 := by
  have hlo' : terminal.val < middle.val := hlo
  have hhi' : middle.val < upper.val := hhi
  omega

/-- A readout that only measures the common gauge datum has the same record for
    each family. Giving the family slots new names cannot change that record. -/
theorem family_independent_record {Family Gauge Reading : Type*}
    (meter : Gauge → Reading) (g : Gauge) (i j : Family) :
    meter ((g, i).1) = meter ((g, j).1) := rfl

end OPH.MamenasVisser.ElectronRoles
