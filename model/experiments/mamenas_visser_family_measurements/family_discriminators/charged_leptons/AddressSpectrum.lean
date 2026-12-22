import Mathlib.Data.Complex.Basic
import Mathlib.Tactic

namespace OPH.MamenasVisser.AddressSpectrum

/-- The complete accepted-turn operator has complementary projector components.
    The identity holds on the full address space at any time. -/
theorem service_power {A : Type*} [Ring A] [Algebra ℂ A] (P Q : A) (z : ℂ)
    (hp : P*P=P) (hq : Q*Q=Q) (hpq : P*Q=0) (hqp : Q*P=0) (h : Q+P=1) (n : ℕ) :
    (Q + z • P)^n = Q + (z^n) • P := by
  induction n with
  | zero => simpa using h.symm
  | succ n ih =>
    rw [pow_succ, ih]
    simp only [add_mul, mul_add, Algebra.mul_smul_comm, Algebra.smul_mul_assoc,
      smul_smul, hp, hq, hpq, hqp, smul_zero, add_zero, zero_add, pow_succ]
    rw [mul_comm z (z ^ n)]

/-- A two-line trace satisfies an order-two recurrence at all equally spaced
    clock exposures. Thus any three consecutive Hankel columns are dependent. -/
theorem trace_recurrence (a b z : ℂ) (n : ℕ) :
    (a+b*z^(n+2)) - (1+z)*(a+b*z^(n+1)) + z*(a+b*z^n) = 0 := by
  simp only [pow_succ]
  ring

/-- Repeated successful checks of the same address multiply its diagonal
    return. Its projector weight fixes the complex amplitude of each block. -/
theorem address_block (p z : ℂ) : (1-p) + z*p = 1+p*(z-1) := by ring

end OPH.MamenasVisser.AddressSpectrum

