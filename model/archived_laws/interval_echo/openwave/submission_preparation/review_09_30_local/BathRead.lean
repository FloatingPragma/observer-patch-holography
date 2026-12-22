import Mathlib

namespace OpenWave.BathRead

/-- A compatible bath sign can be registered on either side of the parent
measurement, with the same joint branch. The projectors here are the effects
implemented by the restored local instruments. -/
theorem chronological_joint {E : Type*} [AddCommGroup E] [Module ℂ E]
    (parentRead bathRead : Module.End ℂ E) (original : E)
    (hDisjoint : bathRead * parentRead = parentRead * bathRead) :
    bathRead (parentRead original) = parentRead (bathRead original) :=
  congrArg (fun operation : Module.End ℂ E => operation original) hDisjoint

/-- The lower-parent record retains eigenvalue +1 of the parent exchange
sign. Its compatible bath sign therefore inherits the measured global sign.
The hot odd and cold even records use the same implication with different
recorded signs. -/
theorem bath_sign_on_lower_parent_record {E : Type*} [AddCommGroup E] [Module ℂ E]
    (parent bath lower : Module.End ℂ E) (original : E) (globalSign : ℂ)
    (hLower : lower * parent = lower)
    (hDisjoint : bath * lower = lower * bath)
    (hTotal : (parent * bath) original = globalSign • original) :
    bath (lower original) = globalSign • lower original := by
  calc
    bath (lower original) = (bath * lower) original := rfl
    _ = (lower * bath) original := by rw [hDisjoint]
    _ = ((lower * parent) * bath) original := by rw [hLower]
    _ = lower ((parent * bath) original) := rfl
    _ = globalSign • lower original := by rw [hTotal, map_smul]

end OpenWave.BathRead
