import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Arbitrary nonnegative multiplicities on the exterior 3+2 module.
Normalize the weak mean to -1. All five continuous traces are hypotheses.
This file supplies the polynomial identity and its consequence without a
copy bound. It does not assume or infer a physical chiral inventory.
-/
namespace ReciprocalSeam.Collective

structure Counts where
  s1 : ℕ
  s2 : ℕ
  s3 : ℕ
  m0 : ℕ
  m1 : ℕ
  m2 : ℕ
  m3 : ℕ
  t0 : ℕ
  t1 : ℕ
  t2 : ℕ
  t3 : ℕ

variable (n : Counts) (x : ℝ)

/-- s, m and t count zero, one and two weak levels. The suffix counts colours. -/
def colour : ℝ := (n.s1 : ℝ) - n.s2 + 2 * ((n.m1 : ℝ) - n.m2) + n.t1 - n.t2

def mixedColour : ℝ := x * n.s1 + 2*x * n.s2 + 2*(x-1)*n.m1 +
    2*(2*x-1)*n.m2 + (x-2)*n.t1 + (2*x-2)*n.t2

def mixedWeak : ℝ := -(n.m0 : ℝ) + 3*(x-1)*n.m1 +
    3*(2*x-1)*n.m2 + (3*x-1)*n.m3

def gravity : ℝ := 3*x*n.s1 + 6*x*n.s2 + 3*x*n.s3 - 2*n.m0 +
    6*(x-1)*n.m1 + 6*(2*x-1)*n.m2 + 2*(3*x-1)*n.m3 -
    2*n.t0 + 3*(x-2)*n.t1 + 3*(2*x-2)*n.t2 + (3*x-2)*n.t3

def cubic : ℝ := 3*x^3*n.s1 + 3*(2*x)^3*n.s2 + (3*x)^3*n.s3 - 2*n.m0 +
    6*(x-1)^3*n.m1 + 6*(2*x-1)^3*n.m2 + 2*(3*x-1)^3*n.m3 -
    8*n.t0 + 3*(x-2)^3*n.t1 + 3*(2*x-2)^3*n.t2 + (3*x-2)^3*n.t3

def countDifference : ℝ :=
  (n.m0 : ℝ) + n.t0 + 3*((n.s2 : ℝ) + n.m2) + n.s3 - n.t3

theorem identity :
    cubic n x = -6*x*(x-2)*(x-1)*colour n - 18*x^2*mixedColour n x -
      6*mixedWeak n x + (9*x^2-6*x+4)*gravity n x + 6*x*(3*x-2)*countDifference n := by
  unfold cubic colour mixedColour mixedWeak gravity countDifference
  ring

theorem balance_or_escape (h0 : 0 < n.m0)
    (hc : colour n = 0) (hm : mixedColour n x = 0) (hw : mixedWeak n x = 0)
    (hg : gravity n x = 0) (hu : cubic n x = 0) :
    3*x=2 ∨ countDifference n=0 := by
  have h : x ≠ 0 := by
    intro he
    rw [he] at hw
    unfold mixedWeak at hw
    have hp : 0 < (n.m0 : ℝ) := Nat.cast_pos.mpr h0
    linarith [Nat.cast_nonneg (α := ℝ) n.m1, Nat.cast_nonneg (α := ℝ) n.m2,
      Nat.cast_nonneg (α := ℝ) n.m3]
  have H := identity n x
  rw [hc, hm, hw, hg, hu] at H
  have hh : (6*x)*(3*x-2)*countDifference n = 0 := by linarith
  rcases mul_eq_zero.mp hh with v|v
  · rcases mul_eq_zero.mp v with a|a
    · exfalso
      apply h
      linarith
    · left
      linarith
  · exact Or.inr v

theorem without_top (h0 : 0 < n.m0) (ht : n.t3 = 0)
    (hc : colour n = 0) (hm : mixedColour n x = 0) (hw : mixedWeak n x = 0)
    (hg : gravity n x = 0) (hu : cubic n x = 0) : 3*x=2 := by
  rcases balance_or_escape n x h0 hc hm hw hg hu with b|e
  · exact b
  · unfold countDifference at e
    rw [ht, Nat.cast_zero] at e
    have hp : 0 < (n.m0 : ℝ) := Nat.cast_pos.mpr h0
    linarith [Nat.cast_nonneg (α := ℝ) n.t0, Nat.cast_nonneg (α := ℝ) n.s2,
      Nat.cast_nonneg (α := ℝ) n.m2, Nat.cast_nonneg (α := ℝ) n.s3]

#print axioms without_top

end ReciprocalSeam.Collective
