import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The detector, two gate normalizations and the finite angular identity.
Probability, clocks as physical standards and the ruler remain separate. -/
namespace V5World.RecordClock

/-- A running high can rise by at most one. -/
theorem one_mark {s h x : ℤ} (prior : s ≤ h) (step : x ≤ 1) :
    max h (s + x) = h ∨ max h (s + x) = h + 1 := by
  omega

/-- With a uniform bound on the accumulated deviations, taking a high
    preserves the nonnegative part of the drift up to that same bound.
    i is any maximizing index, including the empty prefix. -/
theorem high_bound {m i n u e : ℝ} (start : 0 ≤ m) (past : 0 ≤ i) (fin : i ≤ n)
    (endpt : n*u - e ≤ m) (peak : m ≤ i*u + e) (tol : 0 ≤ e) :
    n * max 0 u - e ≤ m ∧ m ≤ n * max 0 u + e := by
  rcases le_total u 0 with neg|pos
  · rw [max_eq_left neg, mul_zero]
    constructor
    · linarith
    · linarith [mul_nonpos_of_nonneg_of_nonpos past neg]
  · rw [max_eq_right pos]
    exact ⟨endpt, le_trans peak (add_le_add_left (mul_le_mul_of_nonneg_right fin pos) _)⟩

/-- a,b are the admission-before-return probabilities. h,g are their
    relative changes. x,y are the conditional polar means. -/
theorem sensitivity {a b x y h g : ℝ} :
    ((b*g*y-a*h*x)*(a+b) - (b*y-a*x)*(a*h+b*g)) / (a+b)^2 =
        a*b*(x+y)*(g-h)/(a+b)^2 := by
  ring

theorem offers {a b : ℝ} (left : 0 < a) (right : 0 < b) :
    (1/a + 1/b) / (a+b) = 1/(a*b) := by
  have joint := add_pos left right
  field_simp
  ring

/-- r,N are sine and cosine at the midpoint, s,c at half-width.
    lo,hi are h at the two ends. rate is the log tick slope per admission.
    The left side corrects for the change of radius at fixed station label.
    The right side is exactly a spatial secant, with both denominators
    ΔF and the conversion factor already expanded. -/
theorem secant {r N s c lo hi : ℝ}
    (rr : r ≠ 0) (nn : N ≠ 0) (ss : s ≠ 0) (cc : c ≠ 0)
    :
    let rate := r*c*(hi-lo)/(2*N*s)
    let avg := (lo+hi)/(2*c)
    (-r)*N^2 * (r^2-s^2)/(r^2*(1-2*s^2)) * (rate/c + r^2*avg/N^2) =
      (r^2-s^2)*((N*c-r*s)*lo-(N*c+r*s)*hi)/(2*s*c*(1-2*s^2)) := by
  dsimp
  field_simp
  ring

/-- Log tick slope in the smooth limit, at fixed measured radius.
    H is the normalized spatial profile, h = N H. -/
theorem fixed_radius {r N h H m L : ℝ} (rr : r ≠ 0) (nn : N ≠ 0)
    (gate : h = N * H) (gradient : L = -r^2 * H / N - m / (r*N^2)) :
    -r*N^2*(L + r^2*h/N^2) = m := by
  rw [gradient, gate]
  field_simp
  ring

end V5World.RecordClock
