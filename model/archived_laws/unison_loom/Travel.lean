import Mathlib.Tactic.LinearCombination
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar implications on the selected clock dictionary. The measured
itineraries, calibration, and map from those itineraries are separate inputs. -/
namespace Loom.Travel

/-- A four-pass chain of spatial displacements to an opposite home. -/
theorem speed {a b c d v : ℝ} (ha : a ≤ v) (hb : b ≤ v)
    (hc : c ≤ v) (hd : d ≤ v) (opp : 2 < a+b+c+d) : 1/2 < v := by linarith

/-- A bend normal to the chord at its midpoint. -/
theorem bend {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
    {x y : V} {s : ℝ} (h : inner ℝ x y = 0)
    (length : ‖x‖^2+‖y‖^2=s^2) :
    ‖x+y‖^2 = s^2 ∧ ‖x-y‖^2 = s^2 := by
  constructor
  · rw [norm_add_sq_real, h]
    linarith
  · rw [norm_sub_sq_real, h]
    linarith

/-- Proper time on two consecutive legs at the same speed. -/
theorem add_age (r a b : ℝ) : r*a + r*b = r*(a+b) := by ring

theorem age_factor {v u : ℝ} (h : u^2=1-v^2) (hu : 0 ≤ u)
    (a : v=4/5 ∨ v=24/25) :
    (v=4/5 ∧ u=3/5) ∨ (v=24/25 ∧ u=7/25) := by
  rcases a with e|e
  · left
    refine ⟨e, ?_⟩
    rw [e] at h
    nlinarith
  · right
    refine ⟨e, ?_⟩
    rw [e] at h
    nlinarith

/-- Fixed comoving curve, unequal optical periods. -/
theorem less_age {u v s t : ℝ} (hs : 0 < s) (ht : s < t)
    (a : u^2=1-s^2) (b : v^2=1-t^2) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    v < u := by nlinarith

/-- Same-clock equality of two independent analyser comparisons. -/
theorem independent {a b c d x y : ℝ} (h : a*d-b*c ≠ 0)
    (l : a*x+b*y=0) (r : c*x+d*y=0) : x=0 ∧ y=0 := by
  have u : (a*d-b*c)*x=0 := by
    linear_combination d*l-b*r
  have v : (a*d-b*c)*y=0 := by
    linear_combination a*r-c*l
  exact ⟨(mul_eq_zero.mp u).resolve_left h,(mul_eq_zero.mp v).resolve_left h⟩

/-- Three equal-duration epochs, squared phases A-B, A-Bz, A-Bz². -/
theorem three (a b z : ℝ) :
    (a-b*z^2)-(a-b*z) = z*((a-b*z)-(a-b)) := by ring

theorem stationary {a b z : ℝ} (hb : 0 < b) (h : a-b*z=a-b) :
    z=1 := by
  have e : b*(z-1)=0 := by linarith
  exact sub_eq_zero.mp ((mul_eq_zero.mp e).resolve_left hb.ne')

/-- Observer 0 to 16, the three alternatives have the order c < a < b.
If all phases are on one branch, neither strict trend is possible. -/
theorem trip {t a b c x y z : ℝ}
    (p : t < c) (q : c < a) (r : a < b)
    (hx : x=t ∨ x=a) (hy : y=t ∨ y=b) (hz : z=t ∨ z=c) :
    ¬ ((x<y ∧ y<z) ∨ (x>y ∧ y>z)) := by
  rcases hx with h|h <;> rcases hy with i|i <;> rcases hz with j|j <;>
    rintro (⟨l,m⟩|⟨l,m⟩) <;> linarith

assert_no_sorry speed
assert_no_sorry bend
assert_no_sorry add_age
assert_no_sorry age_factor
assert_no_sorry less_age
assert_no_sorry independent
assert_no_sorry three
assert_no_sorry stationary
assert_no_sorry trip
end Loom.Travel
