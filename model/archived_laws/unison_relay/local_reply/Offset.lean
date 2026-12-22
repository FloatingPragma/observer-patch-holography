import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-!
# Three wall offsets and four measured round-trip differences

Inputs outside this file include the geometry, the interpretation of the
rotation as proper time, the sign intervals, and the analytic lower bounds
on the departure from waiting in LOOP.md. All coefficients here round out.
-/

namespace UnisonRelay.LocalReply.Offset

/-- Clock offsets at 0 and 5 relative to 1. No synchronization required. -/
theorem one_pair {a b : ℝ} (ha : |a| < 1) (hb : |b| < 1) (hc : |b-a| < 1) :
    |a| ≤ 3/5 ∨ |b| ≤ 3/5 ∨ |b-a| ≤ 2/5 := by
  rw [abs_lt] at ha hb hc
  rw [abs_le, abs_le, abs_le]
  by_cases h : -3/5 ≤ a ∧ a ≤ 3/5
  · exact Or.inl (by constructor <;> linarith [h.1, h.2])
  by_cases j : -3/5 ≤ b ∧ b ≤ 3/5
  · exact Or.inr (Or.inl (by constructor <;> linarith [j.1, j.2]))
  right
  right
  have A : a < -3/5 ∨ 3/5 < a := by
    by_cases s : -3/5 ≤ a
    · exact Or.inr (lt_of_not_ge (fun t => h ⟨s,t⟩))
    · exact Or.inl (lt_of_not_ge s)
  have B : b < -3/5 ∨ 3/5 < b := by
    by_cases s : -3/5 ≤ b
    · exact Or.inr (lt_of_not_ge (fun t => j ⟨s,t⟩))
    · exact Or.inl (lt_of_not_ge s)
  rcases A with h₁ | h₁ <;> rcases B with h₂ | h₂ <;> constructor <;>
    linarith [ha.1, ha.2, hb.1, hb.2, hc.1, hc.2]

/-- f is waiting minus the opposite trip. x,y,z are the three short
trips minus waiting. Only the appropriate one-sided bounds are needed. -/
structure Panel (a b f x y z : ℝ) : Prop where
  causalA : |a| < 1
  causalB : |b| < 1
  causalC : |b-a| < 1
  far : f ≤ 6869/1000000000
  nearA : x ≤ 4592/1000000000
  nearB : y ≤ 4592/1000000000
  nested : z ≤ 4592/1000000000

/-- Bounds supplied by the variational argument at a split K.
No bound on the radius is part of the statement. -/
structure Estimates (a b f x y z R k K D G : ℝ) : Prop where
  low : k ≤ K → 2 * D * R^2 ≤ f
  highA : K ≤ k → |a| ≤ 3/5 → 2 * G * R^2 ≤ x
  highB : K ≤ k → |b| ≤ 3/5 → 2 * G * R^2 ≤ y
  highC : K ≤ k → |b-a| ≤ 2/5 → 2 * G * R^2 ≤ z

theorem dichotomy {a b f x y z R k K D G : ℝ}
    (p : Panel a b f x y z) (h : Estimates a b f x y z R k K D G) :
    2 * D * R^2 ≤ 6869/1000000000 ∨ 2 * G * R^2 ≤ 4592/1000000000 := by
  rcases le_total k K with l | l
  · exact Or.inl ((h.low l).trans p.far)
  right
  rcases one_pair p.causalA p.causalB p.causalC with w | w | w
  · exact (h.highA l w).trans p.nearA
  · exact (h.highB l w).trans p.nearB
  · exact (h.highC l w).trans p.nested

theorem two_bounds {a b f x y z R k : ℝ}
    (p : Panel a b f x y z)
    (initial : Estimates a b f x y z R k (11/4) (92313/1000000) (220845/1000000))
    (refine : R < 61/10000 →
      Estimates a b f x y z R k (121/50) (328285/1000000) (219433/1000000)) :
    R < 61/10000 ∧ R < 3235/1000000 := by
  have step : R < 61/10000 := by
    by_contra h
    have q := mul_self_le_mul_self (by norm_num) (le_of_not_gt h)
    rcases dichotomy p initial with h₁ | h₁ <;> nlinarith
  refine ⟨step, ?_⟩
  by_contra h
  have q := mul_self_le_mul_self (by norm_num) (le_of_not_gt h)
  rcases dichotomy p (refine step) with h₁ | h₁ <;> nlinarith

assert_no_sorry one_pair
assert_no_sorry dichotomy
assert_no_sorry two_bounds

end UnisonRelay.LocalReply.Offset
