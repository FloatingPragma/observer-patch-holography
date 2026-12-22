import Mathlib.Tactic

namespace OPH.MamenasVisser.LocalDaughterReturn

/-- A recorded two-port position routes the whole incident register, up to one scalar. -/
theorem two_stock_branch {V : Type*} [AddCommGroup V] [Module ℂ V]
    (s t : ℂ) (v : V) : (s / 2) • ((t / 2) • v) = (s * t / 4) • v := by
  rw [smul_smul]
  congr 1
  ring

/-- The opposite X-rail amplitude of diag((u+iv)^2,(u-iv)^2) is 2iuv.
The other rail carries the real amplitude u²-v². -/
theorem rail_weights (u v : ℝ) (h : u^2 + v^2 = 1) :
    (2*u*v)^2 + (u^2-v^2)^2 = 1 := by
  calc (2*u*v)^2 + (u^2-v^2)^2 = (u^2+v^2)^2 := by ring
       _ = 1 := by rw [h]; norm_num

/-- The two opposite-sign histories terminate on orthogonal final rail records.
Adding their Born weights removes every dependence on the first sign distribution. -/
theorem local_return (firstLeft firstRight g : ℝ) (h : firstLeft + firstRight = 1) :
    firstLeft * Real.sin (2*g)^2 + firstRight * Real.sin (2*g)^2 =
      Real.sin (2*g)^2 := by rw [← add_mul, h, one_mul]

theorem fold_native_coin (g : ℝ) :
    (2 * Real.cos g * Real.sin g)^2 = Real.sin (2*g)^2 := by
  rw [Real.sin_two_mul]
  ring

/-- A common matched-apparatus acceptance cancels conditioning on a received flight. -/
theorem conditioned_return (launch service ret : ℝ) (h : launch * service ≠ 0) :
    (launch * service * ret) / (launch * service) = ret := by
  exact (div_eq_iff h).2 (mul_comm _ _)
end OPH.MamenasVisser.LocalDaughterReturn
