import Mathlib.Data.Int.Basic

namespace ReciprocalSeam.ColourBudget

inductive Port where
  | vacant | red | green | blue | upper | lower | double

/-- The electric reading is in thirds of the unit. The central reading uses
the primitive integer normalization of the twelve-port generator. -/
structure Reading where
  electric : ℤ
  load : ℤ
  central : ℤ
  colourCount : ℤ
  negativeCount : ℤ

def read : Port → Reading
  | .vacant => ⟨0, 0, 0, 0, 0⟩
  | .red | .green | .blue => ⟨1, 1, 2, 1, 0⟩
  | .upper => ⟨0, 1, -3, 0, 0⟩
  | .lower => ⟨-3, 1, -3, 0, 1⟩
  | .double => ⟨-3, 2, -6, 0, 1⟩

def total (meter : Reading → ℤ) : List Port → ℤ
  | [] => 0
  | p :: rest => meter (read p) + total meter rest

open Reading

theorem register_identities (ports : List Port) :
    total electric ports = total colourCount ports - 3 * total negativeCount ports ∧
    total central ports = 5 * total colourCount ports - 3 * total load ports := by
  induction ports with
  | nil => decide
  | cons p rest ih =>
    have localBudget :
        (read p).electric = (read p).colourCount - 3 * (read p).negativeCount ∧
        (read p).central = 5 * (read p).colourCount - 3 * (read p).load := by
      cases p <;> decide
    simp only [total]
    omega

private theorem count_bounds (ports : List Port) :
    0 ≤ total colourCount ports ∧ 0 ≤ total negativeCount ports ∧
    total colourCount ports + total negativeCount ports ≤ (ports.length : ℤ) := by
  induction ports with
  | nil => decide
  | cons p rest ih =>
    have localBound :
        0 ≤ (read p).colourCount ∧ 0 ≤ (read p).negativeCount ∧
        (read p).colourCount + (read p).negativeCount ≤ 1 := by
      cases p <;> decide
    simp only [total, List.length_cons, Int.natCast_succ]
    omega

/-- Every transition preserving total matter electric charge on at most three
ports has equal initial and final colour occupation. A charged ancilla would
enter the sums and must be counted among the affected ports. -/
theorem electric_preserves_colour_on_three {before after : List Port}
    (smallBefore : before.length ≤ 3) (smallAfter : after.length ≤ 3)
    (conserves : total electric before = total electric after) :
    total colourCount before = total colourCount after := by
  have beforeBound := count_bounds before
  have afterBound := count_bounds after
  have beforeCharge := (register_identities before).1
  have afterCharge := (register_identities after).1
  omega

/-- Conservation of both the primitive central current and load determines
colour occupation on any finite word of the seven matter labels. -/
theorem central_and_load_preserve_colour {before after : List Port}
    (sameCentral : total central before = total central after)
    (sameLoad : total load before = total load after) :
    total colourCount before = total colourCount after := by
  have hb := (register_identities before).2
  have ha := (register_identities after).2
  omega

/-- Four sites suffice for an electric-charge and load conserving pair of
words with different colour counts. The central readings distinguish them.
This witness compares kinematic possibilities on the given alphabet. -/
theorem four_port_witness :
    let before : List Port := [.upper, .upper, .upper, .upper]
    let after : List Port := [.red, .green, .blue, .lower]
    total electric before = 0 ∧ total electric after = 0 ∧
    total load before = 4 ∧ total load after = 4 ∧
    total colourCount before = 0 ∧ total colourCount after = 3 ∧
    total central before = -12 ∧ total central after = 3 ∧
    total central after - total central before = 15 := by decide

end ReciprocalSeam.ColourBudget
