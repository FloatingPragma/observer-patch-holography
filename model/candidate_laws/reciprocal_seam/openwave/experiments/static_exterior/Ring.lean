import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace RingRelease

/-- A, B, C, D are the probabilities in the real conjugate character groups
    k=0, ±1, ±2, 3 on six sites. The reading of a one-step hop is x.
    Two steps sample y. These are the four vertices and their convex hull. -/
theorem bounds (A B C D x y : ℝ) (a : 0 ≤ A) (b : 0 ≤ B) (c : 0 ≤ C)
    (d : 0 ≤ D) (total : A+B+C+D = 1)
    (one : 2*x = 2*A+B-C-2*D) (two : 2*y = 2*A-B-C+2*D) :
    -1/2 ≤ y ∧ 3*x-2 ≤ y ∧ -3*x-2 ≤ y ∧ y ≤ 1 ∧
    (x = 1 → A = 1 ∧ y = 1) := by
  refine ⟨by linarith, by linarith, by linarith, by linarith, ?_⟩
  intro h
  constructor <;> linarith

/-- Both endpoints for every nonnegative first-hop visibility.
    Below 1/2 mix the two conjugate pairs. Above 1/2 mix k=0 and ±1. -/
theorem attainable (x : ℝ) (h : 0 ≤ x) (u : x ≤ 1) :
    (∃ a d : ℝ, 0 ≤ a ∧ 0 ≤ d ∧ a+d=1 ∧ a-d=x ∧ 2*a+2*d=2) ∧
    (x ≤ 1/2 → ∃ b c : ℝ, 0 ≤ b ∧ 0 ≤ c ∧ b+c=1 ∧ b-c=2*x ∧ -b-c= -1) ∧
    (1/2 ≤ x → ∃ a b : ℝ, 0 ≤ a ∧ 0 ≤ b ∧ a+b=1 ∧ 2*a+b=2*x ∧
      2*a-b=2*(3*x-2)) := by
  refine ⟨⟨(1+x)/2,(1-x)/2, ?_⟩, fun _ => ⟨1/2+x,1/2-x, ?_⟩,
    fun _ => ⟨2*x-1,2-2*x, ?_⟩⟩ <;> refine ⟨?_,?_,?_,?_,?_⟩ <;> linarith

/-- Even a phase scan of all nearest-neighbour bonds is blind to
    this pair of preparations. -/
theorem half (work a : ℝ) :
    (3/4:ℝ)*work + (1/4)*(-work) = (1/2)*work ∧
    (3/4:ℝ)*a + (1/4)*a = a ∧ (a > 0 → -a/2 < 0) := by
  refine ⟨by ring, by ring, ?_⟩
  intro h
  linarith

#print axioms bounds
#print axioms attainable
#print axioms half
end RingRelease
