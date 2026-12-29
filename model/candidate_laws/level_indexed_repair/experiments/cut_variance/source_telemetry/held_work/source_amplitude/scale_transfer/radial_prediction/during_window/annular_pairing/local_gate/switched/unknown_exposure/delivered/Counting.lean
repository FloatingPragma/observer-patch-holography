import Mathlib.Tactic

namespace OPH.ApertureDelivery

/-- Every active sender contributes its local reading and forwards the
accepted messages from its own children. Sum these equalities over the tree:
each accepted internal message then occurs once on both sides. -/
theorem root_count (sent internal root own : ℕ)
    (senders : sent = own + internal) (destinations : sent = root + internal) :
    root = own := by omega

/-- Strictly fewer than 40 seals cannot imitate a valid aperture reading
under the declared total budget of twelve science payments. -/
theorem detect_omission (responders early : ℕ)
    (missing : responders < 40) (budget : early ≤ 12) :
    13 * responders + early < 13 * 40 := by omega

/-- The offsets from zero to twelve admit an overlap: forty silent science
counts with all stations present, or one missing station and that many
science counts in the remaining reports. -/
theorem offset_overlap (s : ℕ) (hs : s ≤ 12) :
    40 * s + 0 = 39 * s + s ∧ s ≤ 12 := by omega

end OPH.ApertureDelivery
