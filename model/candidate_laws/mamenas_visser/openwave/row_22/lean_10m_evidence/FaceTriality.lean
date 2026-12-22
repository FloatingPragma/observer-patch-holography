import Mathlib.Data.ZMod.Basic

namespace OPH.MamenasVisser.FaceTriality

-- The four words have respectively 0, 1, 11 and 12 marked ports.
private theorem homogeneous : ∀ a : ZMod 6, 20 * a = 0 → a = 0 ∨ a = 3 := by decide

private theorem isolated : ∀ a b : ZMod 6,
    20 * a = 0 → 15 * a + 5 * b = 0 → a = b := by decide

theorem four_words_force_parity (a b c d : ZMod 6)
    (clear : 20 * a = 0) (singleton : 15 * a + 5 * b = 0)
    (vacancy : 5 * c + 15 * d = 0) (full : 20 * d = 0) :
    (a = 0 ∨ a = 3) ∧ a = b ∧ c = d ∧ (d = 0 ∨ d = 3) :=
  ⟨homogeneous a clear, isolated a b clear singleton,
   (isolated d c full (by rwa [add_comm])).symm, homogeneous d full⟩

#print axioms four_words_force_parity

end OPH.MamenasVisser.FaceTriality
