import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.ReleasedTransport

inductive Profile | vacant | single | double | first | otherFirst | second | otherSecond

def load : Profile → Bool → Bool → Nat
  | .vacant, _, _ => 0
  | .single, _, _ => 1
  | .double, _, _ => 2
  | .first, x, _ => if x then 1 else 0
  | .otherFirst, x, _ => if x then 0 else 1
  | .second, _, y => if y then 1 else 0
  | .otherSecond, _, y => if y then 0 else 1

abbrev Reading := Bool → Bool → ℝ

noncomputable def mixed (f : Reading) : ℝ :=
  f false false - f false true - f true false + f true true

noncomputable def opposing (a b : Nat) : ℝ :=
  if (a = 0 ∧ b = 2) ∨ (a = 2 ∧ b = 0) then 1 else 0

inductive Term | site (f : Nat → ℝ) (p : Profile) | bond (gain : ℝ) (p q : Profile)

noncomputable def read : Term → Reading
  | .site f p, x, y => f (load p x y)
  | .bond gain p q, x, y => gain * opposing (load p x y) (load q x y)

theorem site_or_bond_zero (t : Term) : mixed (read t) = 0 := by
  cases t with
  | site f p => cases p <;> simp [mixed, read, load]
  | bond gain p q => cases p <;> cases q <;> norm_num [mixed, read, load, opposing]

noncomputable def total : List Term → Reading
  | [], _, _ => 0
  | t :: ts, x, y => read t x y + total ts x y

theorem total_zero (terms : List Term) : mixed (total terms) = 0 := by
  induction terms with
  | nil => simp [mixed, total]
  | cons t ts ih =>
    calc
      mixed (total (t :: ts)) = mixed (read t) + mixed (total ts) := by
        simp [mixed, total]
        ring
      _ = 0 := by rw [site_or_bond_zero, ih]; ring

/-- Independent before/after lists permit any common reassignment of origin
profiles and any common gains on the sites and opposing-stock bonds. -/
theorem work_zero (before after : List Term) :
    mixed (fun x y => total after x y - total before x y) = 0 := by
  calc
    _ = mixed (total after) - mixed (total before) := by simp [mixed]; ring
    _ = 0 := by rw [total_zero, total_zero]; ring

end ReciprocalSeam.ReleasedTransport
