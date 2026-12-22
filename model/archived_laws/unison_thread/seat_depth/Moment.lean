import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
A receiver drives and reads coordinate c. In an orthonormal frame its
initial displacements on labels 0 and 1 are both the c unit vector.
The stationary step is x(t+1) = (2I-A)x(t) - x(t-1), with A symmetric.
The three readings determine the squared coupling norm out of c.
This is conditional on the indicated dynamics and detector. It does
not require interpreting an unobserved coordinate as spatial depth.
-/

namespace Thread.Depth
noncomputable section

def moment (r₂ r₃ : ℝ) := r₃ - r₂^2 - r₂ + 1

theorem single (s : ℝ) :
    moment (1-s) ((2-s)*(1-s)-1) = 0 := by
  unfold moment
  ring

theorem mixed (s t w : ℝ) :
    moment (w*(1-s)+(1-w)*(1-t))
      (w*((2-s)*(1-s)-1)+(1-w)*((2-t)*(1-t)-1)) =
    w*(1-w)*(s-t)^2 := by
  unfold moment
  ring

theorem uncertainty (x y u v : ℝ) :
    |moment x y - moment u v| ≤ |y-v| + |x-u| * |x+u+1| := by
  have h : moment x y - moment u v = (y-v) - (x-u)*(x+u+1) := by
    unfold moment
    ring
  rw [h, ← abs_mul]
  exact abs_sub _ _

variable {I : Type*} [Fintype I] [DecidableEq I]

def second (A : I → I → ℝ) (c i : I) : ℝ :=
  (if i = c then 1 else 0) - A i c

def third (A : I → I → ℝ) (c : I) : ℝ :=
  2 * second A c c - 1 - ∑ i, A c i * second A c i

theorem coupling (A : I → I → ℝ) (c : I) (sym : ∀ i, A i c = A c i) :
    moment (second A c c) (third A c) =
      ∑ i ∈ Finset.univ.erase c, (A c i)^2 := by
  have split := Finset.add_sum_erase Finset.univ
    (fun i => A c i * second A c i) (Finset.mem_univ c)
  have tail : ∑ i ∈ Finset.univ.erase c, A c i * second A c i =
      -(∑ i ∈ Finset.univ.erase c, (A c i)^2) := by
    rw [← Finset.sum_neg_distrib]
    apply Finset.sum_congr rfl
    intro i hi
    have ne : i ≠ c := (Finset.mem_erase.mp hi).1
    simp [second, ne, sym i, pow_two]
  unfold moment third
  rw [← split, tail]
  simp [second]
  ring

theorem hidden (A : I → I → ℝ) (c i : I) (sym : ∀ j, A j c = A c j)
    (ne : i ≠ c) : (A c i)^2 ≤ moment (second A c c) (third A c) := by
  rw [coupling A c sym]
  exact Finset.single_le_sum (f := fun j => (A c j)^2)
    (fun j _ => sq_nonneg (A c j)) (Finset.mem_erase.mpr ⟨ne, Finset.mem_univ i⟩)

theorem exactZero (A : I → I → ℝ) (c i : I) (sym : ∀ j, A j c = A c j)
    (ne : i ≠ c) (hz : moment (second A c c) (third A c) = 0) :
    A c i = 0 := by
  have h := hidden A c i sym ne
  rw [hz] at h
  exact sq_eq_zero_iff.mp (le_antisymm h (sq_nonneg _))

assert_no_sorry single
assert_no_sorry mixed
assert_no_sorry uncertainty
assert_no_sorry coupling
assert_no_sorry hidden
assert_no_sorry exactZero

end
end Thread.Depth
