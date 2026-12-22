import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.XOrbitalRulers

/-- Native turns contain one term linear in contrast and one quadratic
term. Two distinct nonzero contrasts determine both components. -/
theorem two_contrasts {s t a b c d : ℝ}
    (hs : s ≠ 0) (ht : t ≠ 0) (different : s ≠ t)
    (first : s*a + s^2*b = s*c + s^2*d)
    (second : t*a + t^2*b = t*c + t^2*d) :
    a = c ∧ b = d := by
  have f : a+s*b = c+s*d := mul_left_cancel₀ hs (by nlinarith only [first])
  have g : a+t*b = c+t*d := mul_left_cancel₀ ht (by nlinarith only [second])
  have product : (s-t)*(b-d) = 0 := by
    nlinarith only [f, g]
  have same : b = d := sub_eq_zero.mp ((mul_eq_zero.mp product).resolve_left (sub_ne_zero.mpr different))
  rw [same] at f
  exact ⟨add_right_cancel f, same⟩

/-- At three booked sides, endpoint sums fix the three generators. -/
theorem triangle_sums {a b c x y z : ℝ}
    (ab : a+b = x+y) (bc : b+c = y+z) (ca : c+a = z+x) :
    a = x ∧ b = y ∧ c = z := by
  exact ⟨by linarith, by linarith, by linarith⟩

/-- If the rulers describe the same physical distances through constant
scales, anchoring them on one side forces equality on the long chord. -/
theorem common_scale_requires_same_ratio {nearC nearM farC farM c m : ℝ}
    (hc : c ≠ 0) (hm : m ≠ 0) (hnearC : nearC ≠ 0) (hnearM : nearM ≠ 0)
    (near : c*nearC = m*nearM) (far : c*farC = m*farM) :
    farC/nearC = farM/nearM := by
  apply (div_eq_div_iff hnearC hnearM).2
  apply mul_left_cancel₀ (mul_ne_zero hc hm)
  calc
    (c*m)*(farC*nearM) = (c*farC)*(m*nearM) := by ring
    _ = (m*farM)*(c*nearC) := by rw [far, near]
    _ = (c*m)*(farM*nearC) := by ring

theorem distinct_intervals_exclude_transfer {c m lowerClear upperMarked : ℝ}
    (hclear : lowerClear ≤ c) (hmarked : m ≤ upperMarked)
    (gap : upperMarked < lowerClear) :
    c ≠ m := by
  linarith

end OPH.MamenasVisser.XOrbitalRulers
