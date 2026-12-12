import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The static Λ implication. Set A to (20 · 4^202) P* ℓ_P² and C to 12π.
Only positive real areas and the local static response law are used.
No observation of a vacuum rate, information capacity or dynamics is an input. -/

namespace ReciprocalSeam.StaticCap

variable {A S C Λ horizon q : ℝ}

/-- On the assumed de Sitter branch, identifying the area alone suffices.
It is also necessary for this numerical answer on that branch. -/
theorem area_iff (ha : 0 < A) (hc : 0 < C) (branch : horizon * Λ = C) :
    horizon = A ↔ Λ = C / A := by
  have hk : Λ ≠ 0 := by
    intro h
    rw [h, mul_zero] at branch
    exact hc.ne branch
  rw [eq_div_iff ha.ne']
  constructor
  · intro h
    rw [← h, mul_comm]
    exact branch
  · intro h
    exact mul_right_cancel₀ hk (by rw [branch, mul_comm, h])

/-- A static, independently surveyed shell answers the same question.
Here q is the stationary shell to centre proper-clock ratio. The response
is the local static law C(1-q²) = Λ S. No physical area of the horizon
appears in the hypotheses. -/
theorem stationary_iff (ha : 0 < A) (hs : 0 < S) (hc : 0 < C)
    (response : C * (1 - q ^ 2) = Λ * S) :
    q ^ 2 = 1 - S / A ↔ Λ = C / A := by
  have link : 1 - q ^ 2 = Λ * S / C := by
    rw [eq_div_iff hc.ne', mul_comm]
    exact response
  rw [show q ^ 2 = 1 - Λ * S / C by linarith, sub_right_inj]
  rw [div_eq_div_iff hc.ne' ha.ne', eq_div_iff ha.ne']
  constructor
  · intro h
    apply mul_right_cancel₀ hs.ne'
    calc
      Λ * A * S = Λ * S * A := by ring
      _ = S * C := h
      _ = C * S := by ring
  · intro h
    calc
      Λ * S * A = Λ * A * S := by ring
      _ = C * S := by rw [h]
      _ = S * C := by ring

/-- The exact residual quantifies loss of sensitivity on a small shell.
The area error and lapse error must be applied to the same survey. -/
theorem response_residual (ha : 0 < A) (hs : 0 < S) (hc : 0 < C)
    (response : C * (1 - q ^ 2) = Λ * S) :
    Λ * A / C - 1 = (1 - S / A - q ^ 2) * (A / S) := by
  field_simp
  linarith only [congrArg (fun t : ℝ => A * t) response]

/-- Zero independent area gives no test even with a perfect central hand. -/
theorem centre (C Λ : ℝ) : C * (1 - (1 : ℝ) ^ 2) = Λ * 0 := by ring

assert_no_sorry area_iff
assert_no_sorry stationary_iff
assert_no_sorry response_residual
assert_no_sorry centre
end ReciprocalSeam.StaticCap
