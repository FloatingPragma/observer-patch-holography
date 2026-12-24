import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Util.AssertNoSorry

/-! Consequences of the angular comparisons. The observations,
confidence bounds and timing hypotheses are given in PROFILES.md. -/
namespace Loom.Profiles

/-- Strict order at a monotone meter implies a strict travel delay gap. -/
theorem delayed {F : ℝ → ℝ} (mono : Monotone F) {x y a b : ℝ}
    (read : F (y - b) < F (x - a)) : y - x < b - a := by
  by_contra! h
  exact read.not_ge (mono (by linarith))

/-- Two reversed orderings constrain optical time with no radius assignment. -/
theorem intervals {F : ℝ → ℝ} (mono : Monotone F) {x y u v a b : ℝ}
    (early : F (y - b) < F (x - a)) (late : F (u - a) < F (v - b)) :
    y - x < v - u := by
  linarith [delayed mono early, delayed mono late]

/-- The range sqrt(a + b x^2) is convex on the angular chord coordinate.
a is the squared radial difference, b is four times the product of radii. -/
theorem chord {a b x z u v w r : ℝ}
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hu : 0 ≤ u) (hw : 0 ≤ w)
    (hr : 0 ≤ r) (hr' : r ≤ 1)
    (A : u^2 = a + b*x^2) (C : w^2 = a + b*z^2)
    (B : v^2 = a + b*(r*x+(1-r)*z)^2) :
    v ≤ r*u+(1-r)*w := by
  have mix : 0 ≤ u*w - (a + b*x*z) := by
    have eq : (u*w)^2 = a*b*(x-z)^2 + (a+b*x*z)^2 := by
      rw [mul_pow, A, C]
      ring
    have t : 0 ≤ a*b*(x-z)^2 := by positivity
    have pos : 0 ≤ u*w := mul_nonneg hu hw
    by_contra! lt
    nlinarith [mul_pos (show 0 < a+b*x*z-u*w by linarith)
      (show 0 < a+b*x*z+u*w by linarith)]
  have identity : (r*u+(1-r)*w)^2 - v^2 =
      2*r*(1-r)*(u*w - (a + b*x*z)) := by
    rw [B]
    calc
      _ = r^2*(u^2-(a+b*x^2)) + (1-r)^2*(w^2-(a+b*z^2)) +
          2*r*(1-r)*(u*w - (a + b*x*z)) := by ring
      _ = _ := by rw [A,C]; ring
  have one : 0 ≤ 1-r := by linarith
  have p : 0 ≤ r*u+(1-r)*w := by positivity
  have q : 0 ≤ 2*r*(1-r)*(u*w - (a + b*x*z)) :=
    mul_nonneg (by positivity) mix
  by_contra! h
  nlinarith [mul_pos (show 0 < v - (r*u+(1-r)*w) by linarith)
    (show 0 < v + (r*u+(1-r)*w) by linarith)]

/-- If C can hear the launch, the remaining optical distances at
A and B have a ratio bounded below, even for unequal comoving radii. -/
theorem remaining {a b c H r : ℝ}
    (reachable : c ≤ H) (hr : r ≤ 1) (bound : b ≤ r*a+(1-r)*c) :
    r*(H-a) ≤ H-b := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hr) (sub_nonneg.mpr reachable)]

/-- The ratio decreases with proper lag in the expanding chart. -/
theorem proper_limit {F R : ℝ → ℝ} (mono : Monotone F) (fall : StrictAnti R)
    {t k a b r : ℝ} (first : F (t+k-b) < F (t-a))
    (floor : r ≤ R (b-a)) : r < R k := by
  have order : k < b-a := by linarith [delayed mono first]
  exact lt_of_le_of_lt floor (fall order)

/-- A response translated in proper labels can preserve all predictions
under a change of optical clock if each optical distance is free. -/
theorem relabel {f g : ℝ → ℝ} (inv : Function.LeftInverse g f)
    (F : ℝ → ℝ) (t a : ℝ) : F (t - g (f a)) = F (t - a) := by rw [inv a]

assert_no_sorry delayed
assert_no_sorry intervals
assert_no_sorry chord
assert_no_sorry remaining
assert_no_sorry proper_limit
assert_no_sorry relabel
end Loom.Profiles
