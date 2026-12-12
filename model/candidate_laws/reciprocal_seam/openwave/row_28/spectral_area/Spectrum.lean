import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.SpectralArea

/-- Binomial average of the shifted record. The negative half is known
    by reflection about -1/2 for a release at rest. -/
noncomputable def walk (p : ℤ → ℝ) : ℕ → ℤ → ℝ
  | 0, t => p t
  | m+1, t => (walk p m (t-1) + walk p m (t+1))/2

theorem shift {p : ℤ → ℝ} {z : ℝ}
    (step : ∀ t, p (t-1) + p (t+1) = 2*(1-z)*p t) (m : ℕ) (t : ℤ) :
    walk p m t = (1-z)^m * p t := by
  induction m generalizing t with
  | zero => simp [walk]
  | succ m ih =>
    rw [walk, ih, ih, ← mul_add, step, pow_succ]
    ring

/-- The factor z is supplied by the rim measurement. -/
theorem window {p : ℤ → ℝ} {z : ℝ}
    (step : ∀ t, p (t-1) + p (t+1) = 2*(1-z)*p t)
    (start : p 0 = 1) (m : ℕ) :
    z*(walk p m 0 - 2*walk p (m+1) 0 + walk p (m+2) 0) =
      z^3*(1-z)^m := by
  rw [shift step, shift step, shift step, start, pow_succ, pow_succ, pow_succ]
  ring

theorem remove_slope {A B x y a b : ℝ} (first : a = A+B*x) (second : b = A+B*y) :
    x*b - y*a = (x-y)*A := by
  rw [first, second]
  ring

/-- Keep the physical area mismatch d and the integrated correction e
    in different terms. Here τ is a light distance, not a duration. -/
theorem transfer {A B τ d z Λ e π I : ℝ}
    (spectrum : A*z = 4*π*I) (area : B = τ^2*A+d)
    (source : Λ*B = 12*π+e) :
    A*(3*z-Λ*τ^2) = 12*π*(I-1)-e+Λ*d := by
  rw [area] at source
  linarith only [spectrum, source]

assert_no_sorry shift
assert_no_sorry window
assert_no_sorry remove_slope
assert_no_sorry transfer
end ReciprocalSeam.SpectralArea
