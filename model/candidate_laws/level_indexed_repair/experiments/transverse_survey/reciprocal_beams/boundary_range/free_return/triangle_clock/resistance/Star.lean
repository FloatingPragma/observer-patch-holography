import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.ReciprocalReturnDistance

/-- H records issue counts divided by three times the number of admissions.
Rows need not yet be symmetric at finite dose. -/
def range (H : Fin 4 → Fin 4 → ℝ) (i j : Fin 4) := H i i + H j j - H i j - H j i

def row (H : Fin 4 → Fin 4 → ℝ) (s : Fin 4) := 3*H 0 s-H 1 s-H 2 s-H 3 s

def star (H : Fin 4 → Fin 4 → ℝ) :=
  3*(range H 0 1 + range H 0 2 + range H 0 3) -
  (range H 1 2 + range H 2 3 + range H 3 1)

theorem star_from_counts (H : Fin 4 → Fin 4 → ℝ) :
    star H = 3*row H 0-row H 1-row H 2-row H 3 := by
  unfold star range row
  ring

/-- Inbound rotor discrepancies give each row a bounded defect from the
unit supply response. This controls the ruler at any positive funded dose. -/
theorem finite_clock_error (H : Fin 4 → Fin 4 → ℝ) (N : ℝ)
    (res : Fin 4 → ℝ) (bound : ∀ i, |res i| ≤ 2)
    (center : N*(row H 0-1) = res 0)
    (one : N*row H 1 = res 1) (two : N*row H 2 = res 2) (three : N*row H 3 = res 3) :
    |N*(star H-3)| ≤ 12 := by
  have contrast : N*(star H-3) = 3*res 0 - res 1 - res 2 - res 3 := by
    rw [star_from_counts, ← center, ← one, ← two, ← three]
    ring
  rw [contrast]
  have h0 := abs_le.mp (bound 0)
  have h1 := abs_le.mp (bound 1)
  have h2 := abs_le.mp (bound 2)
  have h3 := abs_le.mp (bound 3)
  apply abs_le.mpr
  constructor <;> linarith

theorem receipt_only_control (H : Fin 4 → Fin 4 → ℝ) :
    star (fun i j => H i j - (if i=j then (1/3:ℝ) else 0)) = star H - 4 := by
  unfold star range
  simp (config := { decide := true })
  ring

end OPH.ReciprocalReturnDistance
