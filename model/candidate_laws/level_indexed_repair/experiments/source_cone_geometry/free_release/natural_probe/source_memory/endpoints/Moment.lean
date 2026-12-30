import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.PaidTransfer

def endAt {V : Type} (start : V) : List V → V
  | [] => start
  | n::tail => endAt n tail

def along {V : Type} (w : V → ℤ) (start : V) : List V → ℤ
  | [] => 0
  | n::tail => w n - w start + along w n tail

/-- A signed endpoint difference can be summed in any actual payment order. -/
theorem telescope {V : Type} (w : V → ℤ) (start : V) (steps : List V) :
    along w start steps = w (endAt start steps) - w start := by
  induction steps generalizing start with
  | nil => simp [along, endAt]
  | cons n rest ih => simp only [along, endAt, ih]; ring

/-- Whole turns of the three paid outlets cost zero on a harmonic score.
The residual contribution is determined by the two measured ready doors. -/
theorem at_home (w a b c residual : ℤ) (turns : ℕ)
    (harmonic : a+b+c = 3*w) :
    (turns:ℤ)*((a-w)+(b-w)+(c-w)) + residual = residual := by
  have z : (a-w)+(b-w)+(c-w)=0 := by omega
  simp [z]

/-- Summing the separately purchased residuals preserves the path reading
once all complete turns have zero contribution. -/
theorem sum_homes {V : Type} (homes : List V) (raw residue : V → ℤ)
    (each : ∀ h ∈ homes, raw h = residue h) :
    (homes.map raw).sum = (homes.map residue).sum := by
  induction homes with
  | nil => rfl
  | cons h hs ih =>
    simp only [List.map_cons, List.sum_cons]
    rw [each h (by simp), ih (fun x hx => each x (by simp [hx]))]

assert_no_sorry telescope
assert_no_sorry at_home
assert_no_sorry sum_homes
end OPH.PaidTransfer
