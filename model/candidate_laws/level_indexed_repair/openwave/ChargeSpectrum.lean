import Screen.Z6Descent

/-! # Sharp charge on the gauge paper's finite matter code (OW-01)

In electron units each colour level contributes 1/3, each occupied lower
weak level or double contributes −1, and the remaining levels contribute 0.
Signed multiplicities also cover conjugates and differences between preparations.
The results apply to sharp outcomes. Applying them to the repair requires an
identification of the observers' electric readings with this additive charge.
-/

namespace OPH.ChargeSpectrum

/-- Charge of a finite pattern with the given net multiplicities. -/
def charge (colour lowerOrDouble : ℤ) : ℚ :=
  ((colour - 3 * lowerOrDouble : ℤ) : ℚ) / 3

/-- No value on the thirds lattice can be an odd half in the same electron unit.
This includes either sign of e/2 in every colour sector. -/
theorem no_odd_half (thirds k : ℤ) :
    (thirds : ℚ) / 3 ≠ (2 * (k : ℚ) + 1) / 2 := by
  intro h
  have eqRat : 2 * (thirds : ℚ) = 3 * (2 * (k : ℚ) + 1) := by linarith
  have eqInt : 2 * thirds = 3 * (2 * k + 1) := by exact_mod_cast eqRat
  omega

/-- In particular neither daughter of a one-unit parent can have sharp charge
+e/2 on this code, regardless of how the parent was separated. -/
theorem no_half_product (colour lowerOrDouble : ℤ) :
    charge colour lowerOrDouble ≠ 1 / 2 := by
  simpa only [charge, Int.cast_zero, mul_zero, zero_add] using
    no_odd_half (colour - 3 * lowerOrDouble) 0

/-- A pattern's charge is whole exactly when its net colour count has zero
residue. Each independently isolatable product needs its own sector premise. -/
theorem whole_iff_zero_residue (colour lowerOrDouble : ℤ) :
    (∃ k : ℤ, charge colour lowerOrDouble = k) ↔ colour % 3 = 0 := by
  unfold charge
  constructor
  · rintro ⟨k, h⟩
    have hRat := (div_eq_iff (show (3 : ℚ) ≠ 0 by decide)).mp h
    have hInt : colour - 3 * lowerOrDouble = k * 3 := by exact_mod_cast hRat
    omega
  · intro h
    refine ⟨colour / 3 - lowerOrDouble, (div_eq_iff (by decide)).mpr ?_⟩
    exact_mod_cast (show colour - 3 * lowerOrDouble = (colour / 3 - lowerOrDouble) * 3 by omega)

/-- The quotient route covers every weight that descends to the full diagonal
quotient. Write y = 6Y and n = 2T₃, so 6Q = 3n + y. The integer t gives
colour triality modulo 3 and d gives the weak centre parity modulo 2. -/
theorem quotient_weight (y n t d : ℤ) (weak : (n - d) % 2 = 0)
    (descent : (2 * t + 3 * d + y) % 6 = 0) :
    ∃ m : ℤ, 3 * n + y = 6 * m - 2 * t := by
  refine ⟨(n - d) / 2 + (2 * t + 3 * d + y) / 6, ?_⟩
  omega

/-- In sixths of the electron unit a charge in thirds is even, a whole
charge is divisible by six, and an odd half has three times an odd numerator.
Full descent gives all three tests without assuming the five-level table. -/
theorem quotient_spectrum (y n t d : ℤ) (weak : (n - d) % 2 = 0)
    (descent : (2 * t + 3 * d + y) % 6 = 0) :
    (3 * n + y) % 2 = 0 ∧ ((3 * n + y) % 6 = 0 ↔ t % 3 = 0) ∧
      ∀ k : ℤ, 3 * n + y ≠ 3 * (2 * k + 1) := by
  obtain ⟨m, eq⟩ := quotient_weight y n t d weak descent
  refine ⟨by omega, ⟨by omega, by omega⟩, fun k => ?_⟩
  omega

open Z6Descent TraceBalancedKernel

/-- A hypothetical colour and weak singlet on the covering group with U(1)
character z³ has (6Y,t,d) = (3,0,0). Its electric charge is Y = 1/2.
The full diagonal generator acts by half a turn, whereas it acts trivially
on all the original weights. -/
theorem half_singlet_phase :
    phase gen (3, 0, 0) = 3 ∧ ∀ w ∈ realizedWeights, phase gen w = 0 := by decide

/-- Adding just that singlet to the original weight table preserves precisely
the three even powers of the centre generator as a common kernel. -/
theorem kernel_with_half_singlet :
    (Finset.univ.filter fun c : C =>
      (∀ w ∈ realizedWeights, phase c w = 0) ∧ phase c (3, 0, 0) = 0) =
    {0, 2 • gen, 4 • gen} := by decide

end OPH.ChargeSpectrum
