import Mathlib.Tactic

namespace ReciprocalSeam.IncomingPulse

variable {E B W : Type*} [AddCommGroup E] [AddCommGroup B] [AddCommGroup W]

/-- One ordinary field step on a fixed chart. The measured curl and return
kick include the step size. A source-free step has no material-current term. -/
def fieldStep (curl : E →+ B) (kick : B →+ E) : E × B →+ E × B where
  toFun x := (x.1 + kick (x.2 - curl x.1), x.2 - curl x.1)
  map_zero' := by simp
  map_add' x y := by
    apply Prod.ext <;> simp only [Prod.fst_add, Prod.snd_add, map_add, map_sub] <;> abel

/-- Subtract the idle readings of the same preparation from the readings
with an independently launched pulse. The comparison does not use absolute
equality of the initial fields of two material preparations. -/
theorem pulse_change (evolve : W →+ W) (n : ℕ) (background pulse : W) :
    evolve^[n] (background + pulse) - evolve^[n] background = evolve^[n] pulse := by
  induction n with
  | zero => simp
  | succ n ih =>
    simpa only [Function.iterate_succ_apply', map_sub] using congrArg evolve ih

/-- Two targets with no material current during the interval give identical
on-minus-off field comparisons on the common chart, at every lag. This
states equality of observer readings, including when the pulse arrives. -/
theorem crossed_controls (curl : E →+ B) (kick : B →+ E) (n : ℕ)
    (charged control pulse : E × B) :
    (fieldStep curl kick)^[n] (charged + pulse) - (fieldStep curl kick)^[n] charged =
      (fieldStep curl kick)^[n] (control + pulse) - (fieldStep curl kick)^[n] control := by
  rw [pulse_change, pulse_change]

end ReciprocalSeam.IncomingPulse
