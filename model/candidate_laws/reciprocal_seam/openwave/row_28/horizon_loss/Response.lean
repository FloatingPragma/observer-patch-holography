import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace HorizonLoss

/-- Measured entropy loss D on a spherical exterior, for an empty
reference. H is the empty radius squared, s the entropy per squared
radius and m the Schwarzschild length. -/
theorem loss_law {H s r m D : ℝ}
    (mass : 2*H*m=(H-r^2)*r)
    (drop : D=s*(H-r^2)) :
    D^2*(s*H-D) = 4*s^3*H^2*m^2 := by
  rw [drop]
  calc
    _ = s^3*((H-r^2)*r)^2 := by ring
    _ = _ := by rw [← mass]; ring

/-- Two entropy losses at equal successive mass increments suffice. -/
theorem recover {a b S k : ℝ}
    (first : a^2*(S-a)=k)
    (second : b^2*(S-b)=4*k)
    (ha : 0 < a) (hb : 2*a < b) :
    S=(b^3-4*a^3)/(b^2-4*a^2) := by
  have h : 0 < (b-2*a)*(b+2*a) := mul_pos (by linarith) (by linarith)
  apply (eq_div_iff (by linarith : b^2-4*a^2 ≠ 0)).mpr
  linarith

/-- Scaled mass as a function of radius, and its first and second
divided differences with respect to a constant minus radius squared. -/
noncomputable def mass (H a : ℝ) := (H-a^2)*a
noncomputable def slope (H a b : ℝ) := (a^2+a*b+b^2-H)/(a+b)
noncomputable def bend (H a b c : ℝ) :=
  -(a*b+a*c+b*c+H)/((a+b)*(a+c)*(b+c))

theorem first {a b H : ℝ} (ha : 0 < a) (hb : 0 < b) :
    mass H b - mass H a = (a^2-b^2)*slope H a b := by
  unfold mass slope
  field_simp
  ring

theorem second {a b c H : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    slope H b c - slope H a b = (a^2-c^2)*bend H a b c := by
  unfold slope bend
  field_simp
  ring

/-- The second divided difference must decrease on the next triple.
Neither the origin of the mass meter nor the entropy offset enters. -/
theorem next_bend {a b c d H : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hH : 0 < H) (had : d < a) :
    bend H b c d < bend H a b c := by
  have eq : bend H a b c - bend H b c d =
      (a-d)*(a*b*c+a*b*d+a*c*d+b*c*d+H*(a+b+c+d)) /
      ((a+b)*(a+c)*(b+c)*(b+d)*(c+d)) := by
    unfold bend
    field_simp
    ring
  apply sub_pos.mp
  rw [eq]
  have : 0 < a-d := by linarith
  positivity

/-- Known mass increments up to a common gain. Both initial mass and
initial entropy may be nonzero and unknown. -/
theorem affine_row {S u m k t d : ℝ}
    (base : m^2 = u*(S-u)^2)
    (source : (m+k*t)^2 = (u-d)*(S-u+d)^2) :
    (2*u*(S-u)-(S-u)^2)*d + (3*u-2*S)*d^2 -
      (2*m*k)*t - k^2*t^2 = d^3 := by
  linarith

theorem absolute {S u : ℝ} :
    (3*u-2*S)^2 + 3*(2*u*(S-u)-(S-u)^2) = S^2 := by
  ring

assert_no_sorry affine_row
assert_no_sorry absolute
assert_no_sorry loss_law
assert_no_sorry recover
assert_no_sorry first
assert_no_sorry second
assert_no_sorry next_bend
end HorizonLoss
