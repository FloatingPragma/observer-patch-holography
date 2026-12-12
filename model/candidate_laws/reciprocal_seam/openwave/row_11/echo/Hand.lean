import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.Hand

noncomputable def cost (x b : ℝ) := x*x/108 + b*x

/-- Difference between two launches. The offset and linear coefficient cancel. -/
theorem gradient (x y z a b : ℝ) :
    (cost (x+z+a) b - cost (x+z) b) -
    (cost (y+z+a) b - cost (y+z) b) = a*(x-y)/54 := by
  unfold cost
  ring

variable {ι : Type} [Fintype ι]

/-- Real part of a real work comparison after a complex diagonal switch. -/
noncomputable def switched (M : ι → ι → ℝ) (u v x y : ι → ℝ) : ℝ :=
  ∑ j, ∑ l, M j l * ((u j*x j-v j*y j)*(u l*x l-v l*y l) +
    (u j*y j+v j*x j)*(u l*y l+v l*x l))

/-- Reverse the switch and conjugate the input. -/
theorem reverse (M : ι → ι → ℝ) (u v x y : ι → ℝ) :
    switched M u (fun j => -v j) x (fun j => -y j) = switched M u v x y := by
  unfold switched
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  ring

/-- Matching feasible readings in both directions matches attained minima. -/
theorem paired_minima {A B : ℝ → Prop} {l r : ℝ}
    (paired : ∀ t, A t ↔ B t)
    (left : A l) (lowest : ∀ t, A t → l ≤ t)
    (right : B r) (least : ∀ t, B t → r ≤ t) : l = r :=
  le_antisymm (lowest r ((paired r).mpr right)) (least l ((paired l).mp left))

/-- The same two tags cannot have different orientation-independent readings,
even allowing a different positive calibration and zero in each direction. -/
theorem invariant_pair {a b p q c d m n : ℝ} (hp : 0 < p) (hq : 0 < q)
    (f : p*a+c=m) (g : p*b+c=n) (r : q*b+d=m) (s : q*a+d=n) : m=n := by
  have h : (p+q)*(a-b)=0 := by linarith
  have ab := (mul_eq_zero.mp h).resolve_left (ne_of_gt (add_pos hp hq))
  rw [sub_eq_zero.mp ab] at f
  exact f.symm.trans g

end ReciprocalSeam.Hand
