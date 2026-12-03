import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# Interference in the observer's position records

In the two-port, one-stock sector a position record is a pair of exclusive
terminal alternatives. The isolated mixed seam uses the generator
`κ I + g (I - S)/2`, where `S` exchanges the ports. The even and odd
combinations acquire distinct phases and both contribute to each port read.
The dephasing control gives the odd component an unrecorded random sign.
The exposure coordinate is supplied by the replay's clock comparison.
-/

namespace OPH.RepairInterference

open Complex
open scoped ComplexConjugate

noncomputable section

/-- Born probability for a detector outcome fed by two coherent amplitudes. -/
theorem coherent_read (a b : ℂ) :
    normSq (a + b) = normSq a + normSq b + 2 * (a * conj b).re :=
  normSq_add a b

/-- The same two powers survive when the odd sign is randomized and unread. -/
theorem unread_sign_removes_cross_term (a b : ℂ) :
    (normSq (a + b) + normSq (a - b)) / 2 = normSq a + normSq b := by
  rw [normSq_add, normSq_sub]
  ring

/-- The two entries refer to the original and receiving ports, respectively. -/
def seamGenerator (κ g : ℝ) (v : ℂ × ℂ) : ℂ × ℂ :=
  (κ * v.1 + (g : ℂ) * (v.1 - v.2) / 2, κ * v.2 + (g : ℂ) * (v.2 - v.1) / 2)

def parityPorts (a b : ℂ) : ℂ × ℂ := ((a + b) / 2, (a - b) / 2)

/-- Changing the exchange does change the relative phase rate, while a
common contrast energy shifts both sectors equally. -/
theorem seamGenerator_parity (κ g : ℝ) (a b : ℂ) :
    seamGenerator κ g (parityPorts a b) =
      parityPorts ((κ : ℂ) * a) (((κ + g : ℝ) : ℂ) * b) := by
  apply Prod.ext <;> simp only [seamGenerator, parityPorts, Complex.ofReal_add] <;> ring

/-- A launch localized at the source has equal even and odd coefficients. -/
theorem localized_launch : parityPorts 1 1 = (1, 0) := by
  apply Prod.ext <;> norm_num [parityPorts]

/-- A completed exchange swaps the two port records and flips the odd sign. -/
theorem swap_is_odd_sign (a b : ℂ) :
    ((parityPorts a b).2, (parityPorts a b).1) = parityPorts a (-b) := by
  simp [parityPorts, ← sub_eq_add_neg, sub_neg_eq_add]

def phase (energy t : ℝ) : ℂ := exp ((-(energy * t) : ℝ) * I)

theorem phase_power (energy t : ℝ) : normSq (phase energy t) = 1 := by
  rw [phase, normSq_eq_norm_sq, norm_exp_ofReal_mul_I]
  norm_num

/-- The real interference factor depends solely on the energy difference. -/
theorem relative_phase_read (κ g t : ℝ) :
    (phase κ t * conj (phase (κ + g) t)).re = Real.cos (g * t) := by
  unfold phase
  rw [← exp_conj, ← exp_add, ← exp_ofReal_mul_I_re]
  congr 2
  rw [map_mul, conj_ofReal, conj_I]
  push_cast
  ring

/-- Native contrast eight and exchange one implement that swap at exposure π. -/
theorem native_half_turn_is_swap :
    phase 8 Real.pi = 1 ∧ phase 9 Real.pi = -1 := by
  have even : ((-((8 : ℝ) * Real.pi) : ℝ) : ℂ) * I =
      (-4 : ℤ) * (2 * (Real.pi : ℂ) * I) := by
    push_cast
    ring
  have odd : ((-((9 : ℝ) * Real.pi) : ℝ) : ℂ) * I =
      (-4 : ℤ) * (2 * (Real.pi : ℂ) * I) - (Real.pi : ℂ) * I := by
    push_cast
    ring
  constructor
  · rw [phase, even, exp_int_mul_two_pi_mul_I]
  · rw [phase, odd, exp_sub_pi_mul_I, exp_int_mul_two_pi_mul_I]

/-- Two terminal detectors register complementary oscillating probabilities.
One exchange unit is obtained by setting `κ = 8` and `g = 1`. -/
theorem position_counts (κ g t : ℝ) :
    let ports := parityPorts (phase κ t) (phase (κ + g) t)
    normSq ports.1 = (1 + Real.cos (g * t)) / 2 ∧
      normSq ports.2 = (1 - Real.cos (g * t)) / 2 := by
  dsimp [parityPorts]
  constructor
  · rw [normSq_div, normSq_add, phase_power, phase_power, relative_phase_read]
    norm_num [normSq_ofNat]
    ring
  · rw [normSq_div, normSq_sub, phase_power, phase_power, relative_phase_read]
    norm_num [normSq_ofNat]
    ring

/-- At the quarter-turn intervention the subsequent oscillation has a
sine phase. At elapsed zero both conditional swap choices agree on the
position probabilities. -/
theorem quarter_intervention (κ u : ℝ) :
    let ports := parityPorts (phase κ (u + Real.pi / 2))
      (phase (κ + 1) (u + Real.pi / 2))
    normSq ports.1 = (1 - Real.sin u) / 2 ∧
      normSq ports.2 = (1 + Real.sin u) / 2 := by
  simpa only [one_mul, Real.cos_add_pi_div_two, ← sub_eq_add_neg, sub_neg_eq_add]
    using position_counts κ 1 (u + Real.pi / 2)

/-- Forgetting a fair parity sign preserves both sector powers and makes
both observer position probabilities constant. -/
theorem dephased_position_counts (κ g t : ℝ) :
    let a := phase κ t
    let b := phase (κ + g) t
    let original := parityPorts a b
    let reversed := parityPorts a (-b)
    (normSq original.1 + normSq reversed.1) / 2 = 1 / 2 ∧
      (normSq original.2 + normSq reversed.2) / 2 = 1 / 2 := by
  dsimp [parityPorts]
  rw [← sub_eq_add_neg, sub_neg_eq_add]
  simp only [normSq_div, normSq_ofNat]
  have h := unread_sign_removes_cross_term (phase κ t) (phase (κ + g) t)
  rw [phase_power, phase_power] at h
  constructor <;> linarith

end

end OPH.RepairInterference
