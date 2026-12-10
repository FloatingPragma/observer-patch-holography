import Mathlib.Algebra.Group.Hom.Defs

/-! The registered face step acts on an oriented electric seam field and magnetic face flux.
Two fields with equal face circulation and magnetic flux give the same face history after
any number of source-free steps. No size, boost, elapsed-time or matter assumption enters. -/
namespace CapReading

variable {E F : Type*} [AddCommGroup E] [AddCommGroup F]


/-- `kick` includes the face step size; `drift` also includes the inverse face area. -/
def step (curl : E →+ F) (kick : F →+ F) (drift : F →+ E)
    (z : E × F) : E × F :=
  let flux := z.2 - kick (curl z.1)
  (z.1 + drift flux, flux)

def after (curl : E →+ F) (kick : F →+ F) (drift : F →+ E)
    (z : E × F) : Nat → E × F
  | 0 => z
  | n+1 => step curl kick drift (after curl kick drift z n)

/-- An invisible static addition survives with exactly the same flux on every appointment. -/
theorem invisible_addition (curl : E →+ F) (kick : F →+ F)
    (drift : F →+ E) (e g : E) (flux : F) (hg : curl g = 0) (n : Nat) :
    after curl kick drift (e + g, flux) n =
      ((after curl kick drift (e, flux) n).1 + g, (after curl kick drift (e, flux) n).2) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [after, ih, step, map_add, hg, add_zero]
    rw [add_assoc _ g _, add_comm g _, ← add_assoc]

end CapReading
