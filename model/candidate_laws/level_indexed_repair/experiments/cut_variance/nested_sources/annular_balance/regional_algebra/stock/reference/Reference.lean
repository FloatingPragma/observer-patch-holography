import Mathlib.Algebra.Module.LinearMap.Basic
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! A fixed-volume first law on all local transfers can involve at most two
independent per-preparation mean readings: the boundary area and the volume. -/
namespace OPH.RegionalReference

theorem factors_through_volume {E : Type*} [AddCommGroup E] [Module ℝ E]
    (volume residual : E →ₗ[ℝ] ℝ) (stationary : ∀ w, volume w = 0 → residual w = 0) :
    ∃ k : ℝ, ∀ w, residual w = k * volume w := by
  by_cases zero : ∀ w, volume w = 0
  · exact ⟨0, fun w => by simpa using stationary w (zero w)⟩
  push Not at zero
  obtain ⟨u, hu⟩ := zero
  refine ⟨residual u / volume u, fun w => ?_⟩
  have hv : volume (volume u • w - volume w • u) = 0 := by
    simp [mul_comm]
  have h := stationary _ hv
  simp only [map_sub, map_smul, smul_eq_mul] at h
  field_simp
  linarith only [h]

def det (a b c d e f g h i : ℝ) : ℝ := a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g)

theorem two_readers (a b c d e f u v w x y z : ℝ) :
    det (a*u+b*x) (a*v+b*y) (a*w+b*z)
        (c*u+d*x) (c*v+d*y) (c*w+d*z)
        (e*u+f*x) (e*v+f*y) (e*w+f*z) = 0 := by
  unfold det
  ring

theorem counted_responses (s : ℝ) : det s s s 0 s 0 s 0 0 = -s^3 := by
  unfold det
  ring

theorem normalized_bound {x y z e : ℝ}
    (hx : |x| ≤ e) (hy : |y| ≤ e) (hs : |x+y+z| ≤ e) :
    |x| + |y| + |z| ≤ 5*e := by
  have hz : |z| ≤ |x+y+z| + |x| + |y| := calc
    |z| = |((x+y+z)-x)-y| := by congr 1; ring
    _ ≤ |(x+y+z)-x| + |y| := abs_sub _ _
    _ ≤ |x+y+z| + |x| + |y| := by linarith [abs_sub (x+y+z) x]
  linarith

assert_no_sorry factors_through_volume
assert_no_sorry two_readers
assert_no_sorry counted_responses
assert_no_sorry normalized_bound
end OPH.RegionalReference
