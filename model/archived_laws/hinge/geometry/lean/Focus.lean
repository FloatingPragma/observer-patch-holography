import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- A finite implication for ONE interval between two reported readings.
The input relation tying the curvature trace to the squared signal changes
is supplied. No field equation is derived here. -/
namespace Crossing.Hinge
open Finset
theorem focus {ι : Type*} [Fintype ι] (dt dx tide : ι → ℝ)
    (k T delta : ℝ) (positive : ∀ i, 0 < dt i) (posT : 0 < T)
    (nonneg : 0 ≤ k) (duration : ∑ i, dt i = T) (observed : ∑ i, dx i = delta)
    (coupling : ∀ i, tide i = k * (dx i / dt i)^2) :
    k * delta^2 / T ≤ ∑ i, dt i * tide i := by
  have compare (i : ι) :
      (2*k*(delta/T))*dx i - (k*(delta/T)^2)*dt i ≤ dt i*tide i := by
    rw [coupling]
    have h : 0 ≤ k * dt i * (dx i / dt i - delta/T)^2 :=
      mul_nonneg (mul_nonneg nonneg (positive i).le) (sq_nonneg _)
    have hdt := (positive i).ne'
    have step : dt i * (k * (dx i / dt i)^2) -
        ((2*k*(delta/T))*dx i - (k*(delta/T)^2)*dt i) =
          k * dt i * (dx i / dt i - delta/T)^2 := by
      have ht := posT.ne'
      field_simp
      ring
    linarith
  have result := sum_le_sum (s := (univ : Finset ι)) (fun i _ => compare i)
  rw [sum_sub_distrib, ← mul_sum, ← mul_sum, observed, duration] at result
  have eq : 2*k*(delta/T)*delta - (k*(delta/T)^2)*T = k*delta^2/T := by
    have ht := posT.ne'
    field_simp
    ring
  rw [eq] at result
  exact result

#print axioms focus
end Crossing.Hinge
