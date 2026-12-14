import Init

/-!
Scalar consequences of the charge cut, chart comparisons, dispersion
and conservation of work. The operator identities and detector model
are separate hypotheses.
-/
namespace ReciprocalSeam.PairedContacts

/-- Inputs of either sign count. A missing input contributes minus one. -/
theorem signed_cut (colour upper lower : Int)
    (cut : colour - 3*lower = -3)
    (material : (upper + lower) % 2 = 1)
    (spatial : (colour + upper + lower) % 2 = 1) :
    lower % 2 = 1 ∧ (lower ≤ -1 ∨ 1 ≤ lower) := by
  omega

/-- In a matching event at least one lower is added or withdrawn. -/
theorem occupied (colour upper added removed : Int)
    (ha : 0 ≤ added) (hr : 0 ≤ removed)
    (cut : colour - 3*(added-removed) = -3)
    (material : (upper + (added-removed)) % 2 = 1)
    (spatial : (colour + upper + (added-removed)) % 2 = 1) :
    1 ≤ added + removed := by
  have h := signed_cut colour upper (added-removed) cut material spatial
  omega

open Lean.Grind
variable {F : Type} [CommRing F]

theorem reversal (q f : F) :
    ((f+q)^2-f^2) + ((-f+q)^2-(-f)^2) = 2*q^2 := by
  grind

theorem splitting (g h w : F) (square : w^2 = g^2+h^2) :
    (w-g)*(w+g) = h^2 ∧ (w+g)-(w-g) = 2*g := by
  constructor <;> grind

/-- The measured squared frequencies eliminate the choice of branch. -/
theorem determinant (g h w k a b : F) (hw : w^2 = g^2+h^2)
    (ha : a = (w-g)^2+k) (hb : b = (w+g)^2+k) :
    (a-k)*(b-k) = h^4 ∧ a+b-2*k = 4*g^2+2*h^2 := by
  have hp := (splitting g h w hw).1
  rw [ha, hb]
  constructor
  · calc
      _ = ((w-g)*(w+g))^2 := by grind
      _ = h^4 := by rw [hp]; grind
  · grind

theorem dispersion (a b c s : F)
    (sines : s = (2*a-a^2)+(2*b-b^2)+(2*c-c^2)) :
    (a+b+c)^2+s = 2*(a+b+c+a*b+b*c+c*a) := by
  rw [sines]
  grind

theorem axial (a b d v : F) (ha : a^2 = d^2+2*v^2) (hb : b^2 = d^2+4*v^2) :
    2*a^2-b^2 = d^2 ∧ b^2-a^2 = 2*v^2 := by
  rw [ha, hb]
  constructor <;> grind

/-- A store price differs from the measured mean by the signed field and dial. -/
theorem excess (c d f h r t x : F) :
    (c+d)*r-(c+f-h)*t+c*(t-r)+x = d*r-(f-h)*t+x ∧
    -(c-d)*r+(c+f-h)*t+c*(r-t)+x = d*r+(f-h)*t+x := by
  constructor <;> grind

/-- Add the two normalized balances for opposite parking positions. -/
theorem mean_cost (d a b s h : F) :
    (d*a+s*h)+(d*b-s*h) = d*(a+b) := by
  grind

end ReciprocalSeam.PairedContacts
