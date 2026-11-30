import Mathlib.Data.Real.Basic
import Mathlib.Data.Fintype.Basic
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith

namespace OPH.MamenasVisser.ColdGraph

/-- If the measured full charged span is smaller than the first allowed
    positive neutral excess, a passive input cannot reach that product. -/
theorem native_gap_excludes_product (parent daughter span neutral gap : ℝ)
    (charged : parent - daughter ≤ span) (resolved : span < gap)
    (product : gap ≤ neutral) : parent ≠ daughter + neutral := by
  intro closes
  linarith

/-- The same measurements lower-bound any supplied energy that could
    complete the otherwise excluded event. -/
theorem work_floor (parent daughter span neutral gap work : ℝ)
    (charged : parent - daughter ≤ span) (product : gap ≤ neutral)
    (closes : parent + work = daughter + neutral) : gap - span ≤ work := by
  linarith

/-- A positive terminal energy does not indicate an increase if the
    independently prepared input already matches the terminal line. -/
theorem loaded_product (initial terminal : ℝ) (same : terminal = initial) :
    ¬ 0 < terminal - initial := by
  linarith

def accepts (edge : Fin 3 → Fin 3 → Bool) (light middle upper : Fin 3) : Bool :=
  (light != middle) && (light != upper) && (middle != upper) &&
  edge middle light && edge upper middle && edge upper light &&
  !(edge light middle) && !(edge middle upper) && !(edge light upper)

/-- All six assignments fail when there are no cold productive edges. -/
theorem empty_graph_rejects (light middle upper : Fin 3) :
    accepts (fun _ _ => false) light middle upper = false := by
  fin_cases light <;> fin_cases middle <;> fin_cases upper <;> decide

/-- The deliberately supplied lower-triangular sensitivity graph has a
    unique assignment of its three anonymous roles. -/
theorem router_graph_unique (light middle upper : Fin 3) :
    accepts (fun x y => decide (y < x)) light middle upper = true ↔
      light = 0 ∧ middle = 1 ∧ upper = 2 := by
  fin_cases light <;> fin_cases middle <;> fin_cases upper <;> decide

end OPH.MamenasVisser.ColdGraph
