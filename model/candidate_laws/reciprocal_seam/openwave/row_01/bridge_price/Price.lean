import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Terminal work on matched copies at unknown background and calibration. -/
namespace ReciprocalSeam.BridgePrice

def bill (scale offset r f : ℝ) : ℝ := offset + scale * ((f+r)^2 - f^2)
def mean (a b z x y : ℝ) : ℝ := (1-a-b)*z + a*x + b*y

theorem difference (a b a' b' scale offset r f u v : ℝ) :
    let w := bill scale offset r
    mean a' b' (w f) (w (f+u)) (w (f+v)) -
      mean a b (w f) (w (f+u)) (w (f+v)) =
      (2*scale*r) * (u*(a'-a) + v*(b'-b)) := by
  simp only [mean, bill]
  ring

/-- A price contrast in a different comparison checks the meter is live. -/
theorem silent {a b c g u v d : ℝ} (parent : u + v = d)
    (move : a ≠ 0) (quiet : g * (u*a + v*0) = 0)
    (live : g * (u*b + v*c) ≠ 0) : u = 0 ∧ v = d := by
  have gain : g ≠ 0 := by intro h; apply live; rw [h, zero_mul]
  have h := (mul_eq_zero.mp quiet).resolve_left gain
  rw [mul_zero, add_zero] at h
  have hu := (mul_eq_zero.mp h).resolve_right move
  exact ⟨hu, by simpa [hu] using parent⟩

def det (a b c d : ℝ) : ℝ := a*d-b*c

/-- The sum of the two numerators sets the scale. -/
theorem recover {a b c e y z g u v d : ℝ} (parent : u + v = d)
    (one : y = g*(u*a + v*b)) (two : z = g*(u*c + v*e))
    (visible : det y b z e + det a y c z ≠ 0) :
    d ≠ 0 ∧ det a b c e ≠ 0 ∧
    det y b z e / (det y b z e + det a y c z) = u/d := by
  have h1 : det y b z e = (g*det a b c e)*u := by
    rw [one, two]; unfold det; ring
  have h2 : det a y c z = (g*det a b c e)*v := by
    rw [one, two]; unfold det; ring
  rw [h1,h2,← mul_add,parent] at visible ⊢
  have hd : d ≠ 0 := by intro h; apply visible; rw [h, mul_zero]
  refine ⟨hd, ?_, (div_eq_div_iff visible hd).mpr ?_⟩
  · intro h; apply visible; rw [h, mul_zero, zero_mul]
  · ring

theorem surcharge (a b u v g : ℝ) :
    g * (u*a+v*b) + (-g*u)*a + (g*u)*b = g*((u+v)*b) := by ring

/-- Use the same outward double at three appointments.
A detected difference between the calibrations certifies the scale. -/
theorem resident {s z d f j : ℝ}
    (visible : bill s z (-d) (f+d) ≠ bill s z (-d) f) :
    (bill s z (-d) (f+j) - bill s z (-d) f) /
      (bill s z (-d) (f+d) - bill s z (-d) f) = j/d := by
  have hd : d ≠ 0 := by
    intro h
    apply visible
    rw [h, add_zero]
  apply (div_eq_div_iff (sub_ne_zero.mpr visible) hd).mpr
  unfold bill
  ring

assert_no_sorry resident
assert_no_sorry silent
assert_no_sorry difference
assert_no_sorry surcharge
#print axioms recover
end ReciprocalSeam.BridgePrice
