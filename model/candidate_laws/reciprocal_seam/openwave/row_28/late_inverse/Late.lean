import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
A late two-port inverse on three ordered optical samples. The aperture
calibration and the independent geometric hypotheses are separate.
-/

namespace ReciprocalSeam.Late

/-- One application of the time operator gives x₁,y₁,z₁ from the three
taps x,y,z. Eliminate the two other taps and recover the end transfer. -/
theorem eliminate (a b c u v x y z x1 y1 z1 x2 y2 x3 : ℝ)
    (hx : x1 = a*x - u*y) (hy : y1 = b*y - u*x - v*z)
    (hz : z1 = c*z - v*y) (h2 : x2 = a*x1 - u*y1)
    (k2 : y2 = b*y1 - u*x1 - v*z1) (h3 : x3 = a*x2 - u*y2) :
    x2 - (a+b)*x1 + (a*b-u^2)*x = u*v*z ∧
    x3 - (a+b+c)*x2 + (a*b-u^2+c*(a+b)-v^2)*x1
      - (c*(a*b-u^2)-v^2*a)*x = 0 := by
  rw [h3,k2,h2,hx,hy,hz]
  constructor <;> ring

/-- The observed monic cubic and monic quadratic force all three
diagonal entries and both squared couplings, without fitting a pulse. -/
theorem identify (a b c d e : ℝ)
    (t1 : a+b = 4/3) (t0 : a*b-d = 35/81)
    (p2 : a+b+c = 2) (p1 : a*b-d+c*(a+b)-e = 954/729)
    (p0 : c*(a*b-d)-e*a = 204/729) :
    a = 2/3 ∧ b = 2/3 ∧ c = 2/3 ∧ d = 1/81 ∧ e = 1/81 := by
  have hc : c = 2/3 := by linarith
  rw [hc,t1,t0] at p1
  have he : e = 1/81 := by linarith
  rw [he,hc,t0] at p0
  have ha : a = 2/3 := by linarith
  have hb : b = 2/3 := by linarith
  rw [ha,hb] at t0
  exact ⟨ha, hb, hc, by linarith, he⟩

/-- An inner potential greater than the outer one cannot give the same
endpoint diagonal with the same restoring response. -/
theorem end_difference (inside outside left right : ℝ)
    (hin : 1 + inside + left = 6) (hout : 1 + outside + right = 6)
    (decreases : outside < inside) : left < right := by linarith

/-- Equal pitches and the radial area bound imply a strict curvature cut.
The geometry supplies exp(h) times the inner optical radius below the middle. -/
theorem passive (a b h L spring : ℝ) (ha : 0 < a)
    (hh : 0 < h) (smaller : h * a < b)
    (middle : L = 4*b^2) (end_read : L + spring*a^2 = 5*a^2)
    (nonneg : 0 ≤ spring) : 4*h^2 < 5 := by
  have smallSq := mul_self_lt_mul_self (mul_pos hh ha).le smaller
  have weak := mul_nonneg nonneg (sq_nonneg a)
  apply lt_of_mul_lt_mul_right _ (sq_nonneg a)
  nlinarith

/-- All input histories, including decisions determined by the preceding
readings, give the same records when the completed recurrence agrees. -/
def trace {α : Type*} (step : ℕ → α → α) (initial : α) : ℕ → α
  | 0 => initial
  | n+1 => step n (trace step initial n)

theorem same_history {α : Type*} {f g : ℕ → α → α}
    (h : ∀ n x, f n x = g n x) (initial : α) (n : ℕ) :
    trace f initial n = trace g initial n := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [trace, ih, h]

/-- If a second angular response supplies the optical radii up to a
common scale, the unknown scale and both common end supports cancel.
The multiplier k below is cosh(pitch / de Sitter radius). -/
theorem calibrated_ratio (s t u k gain : ℝ) (h : s+u = 2*k*t)
    (hg : 0 < gain) (ht : 0 < t) :
    (gain*s + gain*u) / (2*(gain*t)) = k := by
  apply (div_eq_iff (ne_of_gt (mul_pos (by norm_num) (mul_pos hg ht)) : 2*(gain*t) ≠ 0)).2
  rw [← mul_add, h]
  ring

end ReciprocalSeam.Late
