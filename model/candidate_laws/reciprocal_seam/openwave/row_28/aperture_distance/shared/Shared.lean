import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace SharedReadings

/-- A common answer descends to the shared readings whenever two inputs
with equal shared readings admit a splice of the separate panels. -/
theorem agreement {X A B F Y : Type} (a : X → A) (b : X → B)
    (h : X → F) (f : A → Y) (g : B → Y)
    (agree : ∀ x, f (a x) = g (b x))
    (splice : ∀ x y, h x = h y → ∃ z, a z = a x ∧ b z = b y)
    (x y : X) (same : h x = h y) : f (a x) = f (a y) := by
  obtain ⟨z, left, right⟩ := splice x y same
  rw [← left, agree z, right, ← agree y]

/-- A nonzero quadrature cannot put the fourth point on the same line.
u is the real part of the offset in its denominator, v the imaginary part.
a and b are the two positive off-diagonal readings. -/
theorem opposite {u v a b y : ℝ} (ha : 0 < a) (hb : 0 < b) (nz : v ≠ 0)
    (other : y * (u^2+v^2) = -a*v) : b*y ≠ v := by
  intro h
  have p : 0 < u^2 + v^2 + b*a := by
    have := mul_pos hb ha
    nlinarith [sq_nonneg u, sq_nonneg v]
  apply (mul_ne_zero nz p.ne')
  calc
    v * (u^2+v^2+b*a) = v * (u^2+v^2) + v*(b*a) := by ring
    _ = b * (y*(u^2+v^2)) + v*(b*a) := by rw [← h]; ring
    _ = 0 := by rw [other]; ring

assert_no_sorry agreement
assert_no_sorry opposite
end SharedReadings
