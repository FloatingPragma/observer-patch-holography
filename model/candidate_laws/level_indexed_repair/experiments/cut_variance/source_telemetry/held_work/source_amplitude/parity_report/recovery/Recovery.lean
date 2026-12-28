import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

open scoped BigOperators

namespace OPH.RegionalRecovery

/-- For one common symbol, exact conditional resampling in each direction
forces the whole unnormalized table to be its mass times the two kernels. -/
theorem two_sided_factor {X Y : Type*} [Fintype X] [Fintype Y]
    (p : X → Y → ℝ) (left : X → ℝ) (right : Y → ℝ)
    (recoverRight : ∀ x y, p x y = (∑ j, p x j) * right y)
    (recoverLeft : ∀ x y, p x y = (∑ i, p i y) * left x)
    (x : X) (y : Y) :
    p x y = ((∑ i, ∑ j, p i j) * left x) * right y := by
  have marginal : (∑ j, p x j) = (∑ i, ∑ j, p i j) * left x := by
    calc
      (∑ j, p x j) = ∑ j, (∑ i, p i j) * left x :=
        Finset.sum_congr rfl (fun j _ => recoverLeft x j)
      _ = (∑ j, ∑ i, p i j) * left x := (Finset.sum_mul ..).symm
      _ = _ := by rw [Finset.sum_comm]
  rw [recoverRight x y, marginal]

/-- Two occupied cells of a common fixed product component must have
the same exposure likelihood ratio. -/
theorem cell_ratios_agree {p q a b s t : ℝ}
    (hq : q ≠ 0) (ha : a ≠ 0) (hb : b ≠ 0)
    (first : p * a = s * (q * a)) (second : p * b = t * (q * b)) :
    s = t := by
  have cancel {w k : ℝ} (hw : w ≠ 0) (h : p*w = k*(q*w)) : p = k*q := by
    apply mul_right_cancel₀ hw
    calc p*w = k*(q*w) := h
         _ = (k*q)*w := by ring
  exact mul_right_cancel₀ hq ((cancel ha first).symm.trans (cancel hb second))

/-- A fixed linear channel that recovers two preparations also recovers
their entire affine family wherever the combination gives probabilities. -/
theorem affine_transfer {X : Type*} [Fintype X] (p q kernel : X → ℝ)
    (u v t : ℝ) (hp : (∑ i, p i * kernel i) = u)
    (hq : (∑ i, q i * kernel i) = v) :
    (∑ i, ((1-t)*p i + t*q i) * kernel i) = (1-t)*u + t*v := by
  simp_rw [add_mul, mul_assoc]
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum, hp, hq]

end OPH.RegionalRecovery
