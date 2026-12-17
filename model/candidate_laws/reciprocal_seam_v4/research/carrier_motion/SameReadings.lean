import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Matched histories. Events include the actions chosen by a fixed adaptive
protocol as well as the clock, detector and shared record labels. The two
conditional laws are pulled back to the same alphabet by a specified comparison. -/

namespace ReciprocalSeamV4.SameReadings

variable {E : Type*}

/-- Agreement of conditional readings on reachable histories suffices for
every finite transcript. Nothing is required at a null history. -/
theorem transcripts (p q : List E → ℝ) (u v : List E → E → ℝ)
    (start : p [] = q [])
    (left : ∀ h e, p (e :: h) = p h * u h e)
    (right : ∀ h e, q (e :: h) = q h * v h e)
    (next : ∀ h e, p h ≠ 0 → u h e = v h e) :
    ∀ h, p h = q h := by
  intro h
  induction h with
  | nil => exact start
  | cons e h ih =>
    rw [left, right, ← ih]
    by_cases zero : p h = 0
    · simp [zero]
    · rw [next h e zero]

/-- Conversely, unequal conditional predictions on a reachable history
are incompatible with equality on all finite records. -/
theorem necessary (p q : List E → ℝ) (u v : List E → E → ℝ)
    (left : ∀ h e, p (e :: h) = p h * u h e)
    (right : ∀ h e, q (e :: h) = q h * v h e)
    (equal : ∀ h, p h = q h) (h : List E) (e : E) (live : p h ≠ 0) :
    u h e = v h e := by
  have a := equal (e :: h)
  rw [left, right, ← equal h] at a
  exact mul_left_cancel₀ live a

/-- Difference of measured squares along an edge, with a shared transverse term. -/
theorem directed (x l y : ℝ) :
    x^2+y-((x-l)^2+y)+l^2=2*l*x := by ring

/-- On a fixed calibration, projection onto a plane and a proposed estimate
each incur at most one reference error in root mean square. -/
theorem margin (a b ref proposed planar : ℝ)
    (bound₁ : proposed ≤ a + ref) (bound₂ : b ≤ planar + ref)
    (gap : 2 * ref < b-a) : proposed < planar := by linarith

/-- For a free square-root shell the same velocity implies that the two
gap and inverse-curvature products agree. -/
theorem common_speed (s a b i j : ℝ) (ha : a = i*s^2) (hb : b = j*s^2) :
    a*j = b*i := by rw [ha,hb]; ring

assert_no_sorry transcripts
assert_no_sorry necessary
assert_no_sorry directed
assert_no_sorry margin
assert_no_sorry common_speed
end ReciprocalSeamV4.SameReadings
