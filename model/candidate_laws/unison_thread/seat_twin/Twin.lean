import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace SeatTwin

theorem addLegs {u v a b x y : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v)
    (h₁ : a^2 + x^2 ≤ u^2) (h₂ : b^2 + y^2 ≤ v^2) :
    (a+b)^2 + (x+y)^2 ≤ (u+v)^2 := by
  have hp := mul_le_mul h₁ h₂ (add_nonneg (sq_nonneg b) (sq_nonneg y)) (sq_nonneg u)
  have hs : (a*b + x*y)^2 ≤ (u*v)^2 := by
    nlinarith only [hp, sq_nonneg (a*y-b*x)]
  have h : a*b + x*y ≤ u*v := by
    by_contra! h
    nlinarith only [hs, mul_pos (sub_pos.mpr h)
      (add_pos_of_pos_of_nonneg (lt_of_le_of_lt (mul_nonneg hu hv) h) (mul_nonneg hu hv))]
  nlinarith only [h, h₁, h₂]

/-- Start and end at one inertial home. At the split event the displacement
magnitude in its frame is R. The home-frame times u,v bound the proper
lengths a,b on each leg, even for accelerated paths. -/
theorem reach {u v a b R : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v)
    (h₁ : a^2 + R^2 ≤ u^2) (h₂ : b^2 + R^2 ≤ v^2) :
    (a+b)^2 + 4*R^2 ≤ (u+v)^2 := by
  nlinarith only [addLegs hu hv h₁ h₂]

theorem unitReturn {u v a b R : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v)
    (h₁ : a^2 + R^2 ≤ u^2) (h₂ : b^2 + R^2 ≤ v^2)
    (same : a + b = u + v) : R = 0 := by
  have h := reach hu hv h₁ h₂
  rw [same] at h
  nlinarith

/-- Finite pieces with elapsed lapse budget e, proper duration a and
travel length l relative to a supplied family of reference clocks. -/
inductive Trip : ℝ → ℝ → ℝ → Prop
  | empty : Trip 0 0 0
  | step {e a l E A L : ℝ} (he : 0 ≤ e) (ha : 0 ≤ a) (hl : 0 ≤ l)
    (cost : a^2 + l^2 ≤ e^2) (prior : Trip E A L) : Trip (e+E) (a+A) (l+L)

theorem total {E A L : ℝ} (t : Trip E A L) :
    0 ≤ E ∧ A^2 + L^2 ≤ E^2 := by
  induction t with
  | empty => exact ⟨le_refl _, by nlinarith⟩
  | step he _ _ cost _ ih => exact ⟨add_nonneg he ih.1, addLegs he ih.1 cost ih.2⟩

theorem excess {E D L : ℝ} (t : Trip E D L) (travel : 0 < L) : D < E := by
  nlinarith only [(total t).1, (total t).2, sq_pos_of_pos travel]

assert_no_sorry reach
assert_no_sorry unitReturn
assert_no_sorry total
assert_no_sorry excess

end SeatTwin
