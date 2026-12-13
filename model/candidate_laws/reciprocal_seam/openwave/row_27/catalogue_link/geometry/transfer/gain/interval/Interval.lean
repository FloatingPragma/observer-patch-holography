import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.CrossedIntervals
set_option autoImplicit false

/-- Opposite displacements cancel all sign-independent phase at one pickup.
    This is an identity of lifted phases. The readout must select a branch. -/
noncomputable def difference (g q E z offset : ℝ) :=
  (offset - g*((E+z+q)^2-(E+z)^2)) - (offset - g*((E-z+q)^2-(E-z)^2))

theorem calibrate (g q E F z u v : ℝ) (hg : g ≠ 0) (hq : q ≠ 0) :
    difference g q E z u / difference g q F 1 v = z := by
  have formula (x y w : ℝ) : difference g q x y w = -4 * g * q * y := by
    unfold difference
    ring
  rw [formula, formula]
  field_simp

/-- L, P, R on the three complete crossing paths certified by the fixture.
    The weight of face 57 is two. -/
noncomputable def pulls (a a' b c d : ℝ) : ℝ × ℝ × ℝ :=
  (c * a, -(b * a), b * a - d * a' / 2)

theorem recover (a a' b c d : ℝ) (ha : a ≠ 0) :
    let y := pulls a a' b c d
    y.1 / a = c ∧ -y.2.1 / a = b ∧ 2 * (-y.2.1 - y.2.2) = a' * d := by
  simp only [pulls, neg_neg, mul_div_cancel_right₀ _ ha]
  exact ⟨trivial, trivial, by ring⟩

/-- Any receiver with no direct turn can recover the interval squared under
    a shared reciprocal electric and magnetic calibration. -/
theorem balanced (h r : ℝ) (hr : r ≠ 0) :
    (h*r)*(h/r) = h^2 := by
  field_simp

theorem unique_interval (h k e m u v : ℝ) (hh : 0 < h) (hk : 0 < k)
    (he : e*m = 1) (hu : u*v = 1)
    (same : (h*e)*(h*m) = (k*u)*(k*v)) : h = k := by
  have sq : h^2 = k^2 := by
    calc
      _ = (h*e)*(h*m) := by rw [show h^2 = h^2*(e*m) by rw [he, mul_one]]; ring
      _ = (k*u)*(k*v) := same
      _ = _ := by rw [show (k*u)*(k*v) = k^2*(u*v) by ring, hu, mul_one]
  nlinarith

/-- With both coefficients free, two positive elapsed intervals and two pairs
    of prices give the same primitive gains precisely under a common rescaling. -/
theorem indistinguishable (h k e m u v : ℝ) (hh : 0 < h) (hk : 0 < k) :
    (h*e = k*u ∧ h*m = k*v) ↔ ∃ z : ℝ, 0 < z ∧ k = h*z ∧ u = e/z ∧ v = m/z := by
  constructor
  · rintro ⟨a,b⟩
    refine ⟨k/h, div_pos hk hh, ?_, ?_, ?_⟩
    · field_simp
    · field_simp
      nlinarith
    · field_simp
      nlinarith
  · rintro ⟨z,hz,rfl,rfl,rfl⟩
    constructor <;> field_simp

assert_no_sorry calibrate
assert_no_sorry recover
assert_no_sorry balanced
assert_no_sorry unique_interval
assert_no_sorry indistinguishable

end ReciprocalSeam.CrossedIntervals
