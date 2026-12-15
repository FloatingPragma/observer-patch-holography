import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Matched observations at the same event. The scalar stress components,
diagonal frame and boost calibration are inputs. The metric response is
an extra assumption only in the last two statements. -/

namespace ReciprocalSeam.MatchedBoost

/-- The two squared boost parameters are strictly positive. -/
theorem admissible {s b : ℝ} (hs : 0 < s) (hb : |b| < 6) :
    0 < s*(1-b/6) ∧ 0 < s*(1+b/6) := by
  obtain ⟨lo, hi⟩ := abs_lt.mp hb
  exact ⟨mul_pos hs (by linarith), mul_pos hs (by linarith)⟩

/-- Y minus X, with c the unknown coefficient and b the adjustable asymmetry. -/
noncomputable def contrast (a s b c : ℝ) : ℝ :=
  let ρ := -12*a^3*c
  let px := -a^5/3 - 2*a^5*c
  let py := -px
  let sx := s*(1-b/6)
  let sy := s*(1+b/6)
  ((1+sy)*ρ + sy*py) - ((1+sx)*ρ + sx*px)

theorem residual (a s b c : ℝ) :
    contrast a s b c = 2*s*a^5/3 + 4*s*a^3*c*(a^2-b) := by
  unfold contrast
  ring

theorem matched (a s c : ℝ) : contrast a s (a^2) c = 2*s*a^5/3 := by
  rw [residual, sub_self, mul_zero, add_zero]

/-- Within this family only one setting cancels the coefficient for every c. -/
theorem uniform_iff {a s b : ℝ} (ha : 0 < a) (hs : 0 < s) :
    (∀ c, contrast a s b c = 2*s*a^5/3) ↔ b = a^2 := by
  constructor
  · intro h
    have h1 := h 1
    rw [residual, mul_one] at h1
    have hz : 4*s*a^3*(a^2-b) = 0 := by linarith
    have hp : 0 < 4*s*a^3 := mul_pos (mul_pos (by linarith) hs) (pow_pos ha _)
    exact (sub_eq_zero.mp ((mul_eq_zero.mp hz).resolve_left hp.ne')).symm
  · rintro rfl c
    exact matched a s c

/-- Both observers must use the same trace, offset and response gain. -/
theorem metric {a s c X Y κ tr offset Hx Hy : ℝ}
    (stress : Y-X = contrast a s (a^2) c)
    (x : Hx = κ*(X/30+tr/45)+offset)
    (y : Hy = κ*(Y/30+tr/45)+offset) :
    Hy-Hx = κ*s*a^5/45 := by
  rw [matched] at stress
  rw [x, y, show Y = 2*s*a^5/3 + X by linarith]
  ring

/-- The two reading errors need no independence assumption. -/
theorem resolution {a s κ Hx Hy x y εx εy : ℝ}
    (ideal : Hy-Hx = κ*s*a^5/45)
    (ex : |x-Hx| ≤ εx) (ey : |y-Hy| ≤ εy) :
    |(y-x) - κ*s*a^5/45| ≤ εx+εy := by
  rw [← ideal, abs_le]
  obtain ⟨xlo, xhi⟩ := abs_le.mp ex
  obtain ⟨ylo, yhi⟩ := abs_le.mp ey
  constructor <;> linarith

assert_no_sorry admissible
assert_no_sorry residual
assert_no_sorry matched
assert_no_sorry uniform_iff
assert_no_sorry metric
assert_no_sorry resolution

end ReciprocalSeam.MatchedBoost
