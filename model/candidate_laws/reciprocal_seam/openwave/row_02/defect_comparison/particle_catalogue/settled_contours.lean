import Lean.Elab.Tactic.Omega

/-! Reciprocal Seam v3 settlement puts the three directed repair receipts at
offsets 4, 5 and 6. The terminal detector/booking pass writes offsets 22–47.
Here a terminal record update may write *anything* to the entire latter range.
The graph, enrollment and named enclosing walk are fixed for each comparison. -/

namespace ReciprocalSeam.SettledContours

abbrev Journal (Station : Type) := Station → Fin 48 → UInt8

def terminalUpdate {Station : Type} (baseline proposed : Journal Station) : Journal Station :=
  fun station column => if 22 ≤ column.val then proposed station column else baseline station column

def repairReceipts {Station : Type} (journal : Journal Station) : Station → Fin 3 → UInt8 :=
  fun station port => journal station ⟨4 + port.val, by omega⟩

/-- Every original directed receipt is fixed through any terminal update. -/
theorem repairReceipts_terminalUpdate {Station : Type} (baseline proposed : Journal Station) :
    repairReceipts (terminalUpdate baseline proposed) = repairReceipts baseline := by
  funext station port
  have beforeTerminal : ¬ (22 ≤ 4 + port.val) := by omega
  simp [repairReceipts, terminalUpdate, beforeTerminal]

/-- An observer comparing identical fixed contours after two terminal choices
gets identical readings for every function of the original seam receipts. -/
theorem sameReading {Station Result : Type}
    (reader : (Station → Fin 3 → UInt8) → Result)
    (baseline booked withheld : Journal Station) :
    reader (repairReceipts (terminalUpdate baseline booked)) =
    reader (repairReceipts (terminalUpdate baseline withheld)) := by
  rw [repairReceipts_terminalUpdate, repairReceipts_terminalUpdate]

end ReciprocalSeam.SettledContours
