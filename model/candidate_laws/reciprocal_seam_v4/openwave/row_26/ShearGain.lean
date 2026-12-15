import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite calibration identities for one unit-norm transverse traceless
polarization. The mode law, canonical normalization, variance ratio and
entropy assignments are premises. P denotes π in the physical comparison. -/

namespace ReciprocalSeam.ShearGain

/-- Differentiate v = m x + p/k² with x′ = p and p′ = −k² x. -/
theorem velocity (m k x p : ℝ) (hk : k ≠ 0) :
    x + m*p + (-k^2*x)/k^2 = m*p := by
  field_simp
  ring

/-- Substitute v′ = m p and v″ = p + m p′ in the minimally coupled mode equation. -/
theorem mode (m k x p : ℝ) (hm : m ≠ 0) (hk : k ≠ 0) :
    (p + m*(-k^2*x)) - (2/m)*(m*p) + k^2*(m*x + p/k^2) = 0 := by
  field_simp
  ring

theorem wronskian (m k x p y q : ℝ) :
    (m*x + p/k^2)*(m*q) - (m*y + q/k^2)*(m*p) = m^2*(x*q - y*p) := by
  ring

/-- h = g v and canonical momentum h′/(4κm²), with unit input and output area. -/
theorem canonical_gain (m k x p y q g κ : ℝ) (hm : m ≠ 0) (hκ : κ ≠ 0)
    (flat : x*q - y*p = 1)
    (canonical : g*(m*x + p/k^2)*(g*(m*q)/(4*κ*m^2)) -
      g*(m*y + q/k^2)*(g*(m*p)/(4*κ*m^2)) = 1) :
    g^2 = 4*κ := by
  have eq : g^2/(4*κ)*(x*q-y*p) = (1 : ℝ) := by
    rw [← canonical]
    field_simp
    ring
  rw [flat, mul_one] at eq
  exact (div_eq_one_iff_eq (mul_ne_zero (by norm_num : (4:ℝ) ≠ 0) hκ)).mp eq

theorem variance_entropy (P η κ S R g : ℝ) (hη : η ≠ 0)
    (gain : g^2 = 4*κ) (ratio : R = g^2/5)
    (coupling : κ = 2*P/η) (entropy : S = 4*P*η) :
    5*R*S = 32*P^2 := by
  rw [ratio, gain, coupling, entropy]
  field_simp
  ring

/-- The raw gain assumes J = 2P ψ and averaging over N independent cells. -/
theorem cell_gain (P N p S R g χ : ℝ) (hP : P ≠ 0) (hN : N ≠ 0)
    (balance : 5*R*S = 32*P^2) (ratio : R = g^2/5)
    (cells : S = N*p/4) (raw : g^2 = 4*P^2*χ^2/N) :
    χ^2*p = 32 := by
  apply mul_left_cancel₀ (pow_ne_zero 2 hP)
  calc
    P^2 * (χ^2*p) = 5*R*S := by
      rw [ratio, raw, cells]
      field_simp
    _ = P^2*32 := by rw [balance, mul_comm]

assert_no_sorry velocity
assert_no_sorry mode
assert_no_sorry wronskian
assert_no_sorry canonical_gain
assert_no_sorry variance_entropy
assert_no_sorry cell_gain

end ReciprocalSeam.ShearGain
