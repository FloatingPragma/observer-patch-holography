import Mathlib

namespace OPH.MamenasVisser.FragmentRecords

/-- A global comparison against independent fragment returns has zero connected
amplitude whenever the measured joint operation is the product on its occupied
input. A scalar on the joint interferometer tests its sensitivity. -/
theorem connected_amplitude (a b u : ℂ) :
    u * (a*b) - a*b = (u-1)*(a*b) := by ring

/-- With nonzero visibility, the compound ratio genuinely detects a scalar
contact phase on the coherent implementation used by the observer. -/
theorem ratio_recovers_contact (a b u : ℂ) (ha : a ≠ 0) (hb : b ≠ 0) :
    (u*(a*b))/(a*b) = u := by field_simp

/-- A local sharp tag conserved at every service cannot escape the enrolled
set through a sequence of such services. -/
theorem tape_keeps_word {W S : Type*} (update : W → S → S)
    (word : S → ℕ) (preserve : ∀ w x, word (update w x) = word x)
    (ws : List W) (s : S) : word (ws.foldl (fun x w => update w x) s) = word s := by
  induction ws generalizing s with
  | nil => rfl
  | cons w rest ih => simp only [List.foldl_cons, ih, preserve]

end OPH.MamenasVisser.FragmentRecords
