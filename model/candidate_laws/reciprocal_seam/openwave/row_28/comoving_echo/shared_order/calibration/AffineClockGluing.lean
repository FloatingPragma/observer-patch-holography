import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.Consensus.AffineClockGluing

/-- Two distinct readings fix both gain and origin of an affine hand. -/
theorem two_marks_fix_calibration {a b c d x y : ℝ} (hne : x ≠ y)
    (first : a * x + b = c * x + d) (second : a * y + b = c * y + d) :
    a = c ∧ b = d := by
  have product : (a - c) * (x - y) = 0 := by nlinarith [first, second]
  have gain := (mul_eq_zero.mp product).resolve_right (sub_ne_zero.mpr hne)
  have hac : a = c := sub_eq_zero.mp gain
  exact ⟨hac, by simpa [hac] using first⟩

/-- A directly measured affine change from i to k agrees with the transition
through station j everywhere iff it agrees at two distinct shared marks. -/
theorem chord_iff_two_marks {a b c d e f x y : ℝ} (hne : x ≠ y) :
    (∀ t : ℝ, e*t+f = c*(a*t+b)+d) ↔
    e*x+f = c*(a*x+b)+d ∧ e*y+f = c*(a*y+b)+d := by
  constructor
  · intro h
    exact ⟨h x, h y⟩
  · rintro ⟨hx,hy⟩
    have expand (t : ℝ) : c*(a*t+b)+d = (c*a)*t+(c*b+d) := by ring
    rw [expand] at hx hy
    obtain ⟨he,hf⟩ := two_marks_fix_calibration hne hx hy
    intro t
    rw [he,hf,expand]

/-- For equal outward and return flight times in common units, the local
midpoint equals the remote midpoint even with a measured turnaround wait. -/
theorem reciprocal_wait (start arrive depart finish : ℝ)
    (reciprocal : arrive-start = finish-depart) :
    (start+finish)/2 = (arrive+depart)/2 ∧
    (finish-start)/2-(depart-arrive)/2 = arrive-start ∧
    (start+finish)/2-arrive = (depart-arrive)/2 := by
  constructor
  · linarith
  constructor <;> linarith

end OPH.Consensus.AffineClockGluing
