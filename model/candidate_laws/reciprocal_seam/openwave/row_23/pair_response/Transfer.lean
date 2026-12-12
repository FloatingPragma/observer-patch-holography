import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

namespace ReciprocalSeam.OW23.PairResponse

open Complex

/-- A stored field phase depends on whether each of two interfering
histories occupied the moved word. Equal words give c and different
words give p z and q w, where z,w are inverse turns. -/
def response (c p q z w : ℂ) : ℂ := c + p*z + q*w

/-- Tomography of the unread one-contact response. The A=0 calibration
uses no turn, a quarter turn and its inverse. -/
theorem three_settings (c p q z w : ℂ) :
    let f := response c p q 1 1
    let u := response c p q I (-I)
    let v := response c p q (-I) I
    response c p q z w =
      (u+v)/2 + (f-(u+v)/2)*((z+w)/2) + ((u-v)/2)*((w-z)*I/2) := by
  dsimp [response]
  ring_nf
  simp only [I_sq]
  ring

/-- Keeping a word mark makes the cross histories orthogonal.
The A-induced turn y of B is the only remaining relative phase. -/
theorem marked (c y z w : ℂ) :
    y * response c 0 0 z w = y * response c 0 0 1 1 := by
  simp [response]

/-- Different fixed settings of the same total duration cannot
define a gain depending only on that duration if their readings differ. -/
theorem inconsistent_at_equal_duration (g : ℕ → ℝ) (x y : ℝ)
    (a : x = g (1 + 11)) (b : y = g (6 + 6)) (hne : x ≠ y) : False := by
  apply hne
  rw [a, b]

/-- One local emission, independently measured, fixes every
resolved signed component. No division by the bare direct path is needed. -/
theorem component (u v a m p q background reference : ℝ)
    (emission : u = background + a + (p-reference)*m)
    (control : v = background + (q-reference)*m) (resolved : m ≠ 0) :
    (u-v-a)/m = p-q := by
  rw [emission, control]
  apply (div_eq_iff resolved).2
  ring

end ReciprocalSeam.OW23.PairResponse
