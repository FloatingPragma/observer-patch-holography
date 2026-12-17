import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Monitored neutral exchange and an occupancy comparison.
    Ranges are contact spacings. No metric or proper time is assumed. -/

namespace V5World.Arrival

theorem linear {n : ℕ} (p : ℕ → ℝ) (zero : p 0 = 0)
    (step : ∀ j, j+2 ≤ n → 2 * p (j+1) = p j + p (j+2))
    (i : ℕ) (hi : i ≤ n) : p i = (i:ℝ) * p 1 := by
  have pair : ∀ k : ℕ, k ≤ n →
      p k = (k:ℝ) * p 1 ∧ (k+1 ≤ n → p (k+1) = ((k:ℝ)+1) * p 1) := by
    intro k
    induction k with
    | zero =>
      intro _
      simp [zero]
    | succ k ih =>
      intro h
      have prev := ih (Nat.le_of_succ_le h)
      have curr := prev.2 h
      constructor
      · simpa using curr
      · intro h'
        have next := step k h'
        push_cast
        linarith [prev.1]
  exact (pair i hi).1

/-- Squared rate relative to blank and an independent two-visit transfer. -/
theorem two_readers {n : ℕ} (p : ℕ → ℝ) (zero : p 0 = 0) (far : p n = 1)
    (step : ∀ j, j+2 ≤ n → 2 * p (j+1) = p j + p (j+2))
    {a u d v F pass : ℝ} (entry : u = a * p 1)
    (change : d = (1-u)/2) (renew : v^2 = d) (scale : F = 2*v^2)
    (held : pass = 1-u) :
    F = pass ∧ n * (1-F) = a := by
  have exit : (n:ℝ)*p 1=1 := by rw [← linear p zero step n le_rfl, far]
  have eq : F = 1-u := by linarith
  refine ⟨eq.trans held.symm, ?_⟩
  rw [eq, sub_sub_cancel, entry, mul_left_comm, exit, mul_one]

/-- Local turning frequency, squared clock difference and inverse product. -/
theorem turn {r a u w F G t : ℝ} (at_r : r*u = a)
    (at_next : (r+1)*w = a) (tick : F = 1-u) (later : G = 1-w)
    (nested : t = u-w) : G-F = t ∧ r*(r+1)*t = a := by
  constructor
  · linarith
  · rw [nested]
    linear_combination (r+1) * at_r - r * at_next

/-- Pairing two independent final reports squares the hit probability. -/
theorem separated (u : ℝ) :
    2 * (2 * ((1+u)/2) * ((1-u)/2)) = 1-u^2 := by ring

/-- In a static areal chart the normal and radial coefficients must
    both be identified for this initial acceleration conclusion. -/
theorem release_at_rest {F B grad accel : ℝ} (pos : 0 < F)
    (same : B=F) (geo : 2 * F * accel = -B * grad) :
    accel = -grad/2 := by
  rw [same] at geo
  apply mul_left_cancel₀ pos.ne'
  linarith

/-- Local clock differences for an inner and outer interval of equal
    areal width. The two bounds are the comparison of optical integrals
    with their endpoint values. No derivative at a sample is needed. -/
theorem optical_bound {x y near far C : ℝ}
    (inner : C ≤ x * near) (outer : y * far ≤ C) :
    y * far ≤ x * near := outer.trans inner

theorem prompt_conflict {x y dt C : ℝ} (pos : 0 < dt) (rises : x < y)
    (inner : C ≤ x * dt) (outer : y * dt ≤ C) : False := by
  exact (not_lt.mpr (optical_bound inner outer)) (mul_lt_mul_of_pos_right rises pos)

/-- If the measured clock is retained, the inner areal interval
    must be shorter than the outer one for equal optical durations. -/
theorem ruler_test {x y dt K a b : ℝ} (pos : 0 < dt) (rises : x < y)
    (scale : 0 < K) (inner : K*a ≤ x*dt) (outer : y*dt ≤ K*b) : a < b := by
  exact lt_of_mul_lt_mul_left
    (lt_of_le_of_lt inner (lt_of_lt_of_le (mul_lt_mul_of_pos_right rises pos) outer))
    scale.le

/-- When both prompt times agree, subsume their common duration
    and per-launch gain into k. Bounds use two different endpoints. -/
theorem two_launches {a b k l x y u v : ℝ}
    (da : 0 < a) (hp : 0 < k) (hm : 0 < l)
    (fast : x*k ≥ a) (far : b ≥ y*k) (slow : a ≥ u*l) (last : v*l ≥ b)
    (lo : 122*x < 100*y) (hi : 100*v < 112*u) : False := by
  have h := mul_lt_mul_of_pos_right lo hp
  have g := mul_lt_mul_of_pos_right hi hm
  linarith

assert_no_sorry two_launches
assert_no_sorry optical_bound
assert_no_sorry prompt_conflict
assert_no_sorry ruler_test
assert_no_sorry linear
assert_no_sorry two_readers
assert_no_sorry turn
assert_no_sorry separated
assert_no_sorry release_at_rest
end V5World.Arrival
