import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Matrix.Mul

/-!
# The repair law: the clock hand of a register

WHAT IS READ.  The credit count of a register, which turns its clock hand.  The clock hand is a
three-level dial with a supplied reference state and a supplied probe
`f p = (1, ω ^ p, ω ^ (2 p)) / √3` (`probe`), where `ω = exp (2 π i / 3)` (`omega`).  Each credit
advances the modular parameter of the reference by `Δu = 2 π / (3 log 3)` (`creditStep`).

WHAT IS ASSUMED.  The reference is the positive diagonal state `σ = diag (1, 3, 9) / 13`
(`weight`).  For positive weights `w` the operator `σ ^ (i u) = exp (i u log σ)` is the diagonal
matrix of the phases `exp (i u log (w k))` (`phase`).  It acts on a vector entry by entry (`act`),
and the modular flow is `α_u (A) = σ ^ (i u) A σ ^ (- i u)` (`flow`).  The weights, the probe and
the step are supplied, and no record of the rule selects them.

WHAT IS PROVED.

* `phase_creditStep`, `norm_creditPhase`: `σ ^ (i Δu)` is `diag (1, ω, ω ^ 2)` times one phase `c`
  of modulus one.
* `act_creditStep`: one credit carries the probe `f p` to `c f (p + 1)`.  `iterate_act`: `j`
  credits in a row advance the parameter by `j Δu`.  `credits_probe`: after `j` credits the probe
  prepared at `p` stands at `c ^ j f (p + j)`.  `probe_mod`: the probe depends on its index modulo
  three, so the dial shows the sector `(p + j) % 3`, and `laps` splits the count `j` into `j / 3`
  laps and `j % 3` further sectors.
* `flow_three_steps`: three credits act as the identity, `α_{3 Δu} (A) = A` for every matrix `A`.
* `flow_equal_weights`, `act_equal_weights`: with equal weights the flow is the identity at every
  parameter, and every vector, the probe included, is multiplied by one constant.

The credit count is the register's own clock: it counts the register's receipts.  It is no
elapsed time.  The phases of the dial follow from the supplied weights, probe and step.
-/

noncomputable section

namespace OPH.PayRule.Clock

/-- The weights of the reference state `σ = diag (1, 3, 9) / 13`. -/
def weight (k : Fin 3) : ℝ := 3 ^ (k : ℕ) / 13

/-- The phase of `σ ^ (i u) = exp (i u log σ)` on the basis vector `k`, for the weights `w`. -/
def phase (w : Fin 3 → ℝ) (u : ℝ) (k : Fin 3) : ℂ :=
  Complex.exp (((u * Real.log (w k) : ℝ) : ℂ) * Complex.I)

/-- The cube root of unity `ω = exp (2 π i / 3)`. -/
def omega : ℂ := Complex.exp (((2 * Real.pi / 3 : ℝ) : ℂ) * Complex.I)

/-- The step of the modular parameter per credit, `Δu = 2 π / (3 log 3)`. -/
def creditStep : ℝ := 2 * Real.pi / (3 * Real.log 3)

/-- The phase in front of `diag (1, ω, ω ^ 2)` in `σ ^ (i Δu)`, namely `exp (- i Δu log 13)`. -/
def creditPhase : ℂ := Complex.exp (((-(creditStep * Real.log 13) : ℝ) : ℂ) * Complex.I)

/-- The probe `f p = (1, ω ^ p, ω ^ (2 p)) / √3`. -/
def probe (p : ℕ) (k : Fin 3) : ℂ := omega ^ (p * (k : ℕ)) / (Real.sqrt 3 : ℂ)

/-- The action of `σ ^ (i u)` on a vector: each entry is multiplied by its phase. -/
def act (w : Fin 3 → ℝ) (u : ℝ) (v : Fin 3 → ℂ) : Fin 3 → ℂ := fun k => phase w u k * v k

/-- The entry `k` of `act w u v` is the entry `k` of `v` times its phase. -/
theorem act_apply (w : Fin 3 → ℝ) (u : ℝ) (v : Fin 3 → ℂ) (k : Fin 3) :
    act w u v k = phase w u k * v k := rfl

/-- The modular flow `α_u (A) = σ ^ (i u) A σ ^ (- i u)`. -/
def flow (w : Fin 3 → ℝ) (u : ℝ) (A : Matrix (Fin 3) (Fin 3) ℂ) :
    Matrix (Fin 3) (Fin 3) ℂ :=
  Matrix.diagonal (phase w u) * A * Matrix.diagonal (phase w (-u))

/-- `ω` is a cube root of unity. -/
theorem omega_pow_three : omega ^ 3 = 1 := by
  rw [omega, ← Complex.exp_nat_mul]
  have h : ((3 : ℕ) : ℂ) * (((2 * Real.pi / 3 : ℝ) : ℂ) * Complex.I)
      = 2 * Real.pi * Complex.I := by
    push_cast
    ring
  rw [h, Complex.exp_two_pi_mul_I]

/-- A power of `ω` depends on its exponent modulo three. -/
theorem omega_pow_mod (n : ℕ) : omega ^ n = omega ^ (n % 3) := by
  conv_lhs => rw [← Nat.div_add_mod n 3, pow_add, pow_mul, omega_pow_three, one_pow, one_mul]

/-- Advancing the parameter `j` times multiplies each phase by itself `j` times. -/
theorem phase_nat_mul (w : Fin 3 → ℝ) (u : ℝ) (j : ℕ) (k : Fin 3) :
    phase w ((j : ℝ) * u) k = phase w u k ^ j := by
  rw [phase, phase, ← Complex.exp_nat_mul]
  congr 1
  push_cast
  ring

/-- The phases at the opposite parameter are the inverse phases. -/
theorem phase_neg (w : Fin 3 → ℝ) (u : ℝ) (k : Fin 3) :
    phase w (-u) k = (phase w u k)⁻¹ := by
  rw [phase, phase, ← Complex.exp_neg]
  congr 1
  push_cast
  ring

/-- **The step of one credit.**  At the parameter `Δu` the phases of `σ ^ (i Δu)` are
`c ω ^ k` with one phase `c`: the operator is `diag (1, ω, ω ^ 2)` up to that phase. -/
theorem phase_creditStep (k : Fin 3) :
    phase weight creditStep k = creditPhase * omega ^ (k : ℕ) := by
  have h3 : Real.log 3 ≠ 0 := (Real.log_pos (by norm_num)).ne'
  have key : creditStep * Real.log 3 = 2 * Real.pi / 3 := by
    rw [creditStep, div_mul_eq_mul_div, mul_div_mul_right _ _ h3]
  have hlog : Real.log (weight k) = ((k : ℕ) : ℝ) * Real.log 3 - Real.log 13 := by
    have h1 : (3 : ℝ) ^ (k : ℕ) ≠ 0 := pow_ne_zero _ (by norm_num)
    have h2 : (13 : ℝ) ≠ 0 := by norm_num
    rw [weight, Real.log_div h1 h2, Real.log_pow]
  have hreal : creditStep * Real.log (weight k)
      = -(creditStep * Real.log 13) + ((k : ℕ) : ℝ) * (2 * Real.pi / 3) := by
    rw [hlog, ← key]
    ring
  rw [phase, creditPhase, omega, hreal, ← Complex.exp_nat_mul, ← Complex.exp_add]
  congr 1
  push_cast
  ring

/-- The phase `c` has modulus one. -/
theorem norm_creditPhase : ‖creditPhase‖ = 1 := by
  rw [creditPhase]
  exact Complex.norm_exp_ofReal_mul_I _

/-- Multiplying the probe `f p` entry by entry with `ω ^ k` gives the probe `f (p + 1)`. -/
theorem turn_probe (p : ℕ) (k : Fin 3) : omega ^ (k : ℕ) * probe p k = probe (p + 1) k := by
  rw [probe, probe, ← mul_div_assoc, ← pow_add]
  congr 2
  ring

/-- **One credit.**  One credit carries the probe `f p` to `c f (p + 1)`. -/
theorem act_creditStep (p : ℕ) :
    act weight creditStep (probe p) = fun k => creditPhase * probe (p + 1) k := by
  funext k
  rw [act_apply, phase_creditStep, ← turn_probe, mul_assoc]

/-- **Credits in a row.**  `j` credits, each advancing the parameter by `u`, act as one advance
of the parameter by `j u`. -/
theorem iterate_act (w : Fin 3 → ℝ) (u : ℝ) (j : ℕ) (v : Fin 3 → ℂ) :
    (act w u)^[j] v = act w ((j : ℝ) * u) v := by
  induction j with
  | zero =>
    funext k
    rw [Function.iterate_zero_apply, act_apply, phase_nat_mul, pow_zero, one_mul]
  | succ j ih =>
    funext k
    rw [Function.iterate_succ_apply', act_apply, ih, act_apply, act_apply, phase_nat_mul,
      phase_nat_mul]
    ring

/-- The phases at the parameter `j Δu` are `c ^ j ω ^ (j k)`. -/
theorem phase_credits (j : ℕ) (k : Fin 3) :
    phase weight ((j : ℝ) * creditStep) k = creditPhase ^ j * omega ^ (j * (k : ℕ)) := by
  rw [phase_nat_mul, phase_creditStep, mul_pow, ← pow_mul, Nat.mul_comm]

/-- At the parameter `j Δu` the probe prepared at `p` stands at `c ^ j f (p + j)`. -/
theorem act_credits (p j : ℕ) :
    act weight ((j : ℝ) * creditStep) (probe p) = fun k => creditPhase ^ j * probe (p + j) k := by
  funext k
  rw [act_apply, phase_credits, probe, probe, add_mul, pow_add]
  ring

/-- **After `j` credits.**  The probe prepared at `p` stands at `c ^ j f (p + j)` after `j`
credits. -/
theorem credits_probe (p j : ℕ) :
    (act weight creditStep)^[j] (probe p) = fun k => creditPhase ^ j * probe (p + j) k := by
  rw [iterate_act, act_credits]

/-- Three further credits bring the probe back to its sector. -/
theorem probe_add_three (p : ℕ) : probe (p + 3) = probe p := by
  funext k
  rw [probe, probe, add_mul, pow_add, pow_mul omega 3, omega_pow_three, one_pow, mul_one]

/-- The probe depends on its index modulo three. -/
theorem probe_mod (p : ℕ) : probe p = probe (p % 3) := by
  have h : ∀ m q : ℕ, probe (q + 3 * m) = probe q := by
    intro m q
    induction m with
    | zero => rw [mul_zero, add_zero]
    | succ m ih => rw [mul_add, mul_one, ← add_assoc, probe_add_three, ih]
  conv_lhs => rw [← Nat.mod_add_div p 3]
  exact h _ _

/-- The dial after `j` credits shows the sector `(p + j) % 3`, which is `j % 3` sectors on from the
sector `p % 3` where the probe started. -/
theorem sector_after_credits (p j : ℕ) : (p + j) % 3 = (p % 3 + j % 3) % 3 := Nat.add_mod p j 3

/-- The count `j` of credits is `j / 3` laps of the dial and `j % 3` further sectors. -/
theorem laps (j : ℕ) : 3 * (j / 3) + j % 3 = j := Nat.div_add_mod j 3

/-- At the parameter `3 Δu` every phase is `c ^ 3`. -/
theorem phase_three_steps (k : Fin 3) :
    phase weight (3 * creditStep) k = creditPhase ^ 3 := by
  have e : (3 : ℝ) * creditStep = ((3 : ℕ) : ℝ) * creditStep := by norm_num
  rw [e, phase_nat_mul, phase_creditStep, mul_pow, ← pow_mul, Nat.mul_comm, pow_mul,
    omega_pow_three, one_pow, mul_one]

/-- **Three credits act as the identity.**  `α_{3 Δu} (A) = A` for every matrix `A`. -/
theorem flow_three_steps (A : Matrix (Fin 3) (Fin 3) ℂ) : flow weight (3 * creditStep) A = A := by
  ext i j
  have hc : creditPhase ^ 3 ≠ 0 := pow_ne_zero 3 (Complex.exp_ne_zero _)
  rw [flow, Matrix.mul_diagonal, Matrix.diagonal_mul, phase_neg, phase_three_steps,
    phase_three_steps, mul_comm _ (A i j), mul_inv_cancel_right₀ hc]

/-- With equal weights `a` every phase is `exp (i u log a)`. -/
theorem phase_equal_weights (w : Fin 3 → ℝ) (a : ℝ) (hw : ∀ k, w k = a) (u : ℝ) (k : Fin 3) :
    phase w u k = Complex.exp (((u * Real.log a : ℝ) : ℂ) * Complex.I) := by
  rw [phase, hw k]

/-- **Equal weights: the flow is trivial.**  If all weights are equal, `α_u (A) = A` for every
parameter `u` and every matrix `A`. -/
theorem flow_equal_weights (w : Fin 3 → ℝ) (a : ℝ) (hw : ∀ k, w k = a) (u : ℝ)
    (A : Matrix (Fin 3) (Fin 3) ℂ) : flow w u A = A := by
  ext i j
  have hne := Complex.exp_ne_zero (((u * Real.log a : ℝ) : ℂ) * Complex.I)
  rw [flow, Matrix.mul_diagonal, Matrix.diagonal_mul, phase_neg, phase_equal_weights w a hw,
    phase_equal_weights w a hw, mul_comm _ (A i j), mul_inv_cancel_right₀ hne]

/-- **Equal weights: the probe stays.**  If all weights are equal, `σ ^ (i u)` multiplies every
vector, the probe included, by the one constant `exp (i u log a)`. -/
theorem act_equal_weights (w : Fin 3 → ℝ) (a : ℝ) (hw : ∀ k, w k = a) (u : ℝ)
    (v : Fin 3 → ℂ) :
    act w u v = fun k => Complex.exp (((u * Real.log a : ℝ) : ℂ) * Complex.I) * v k := by
  funext k
  rw [act_apply, phase_equal_weights w a hw]

end OPH.PayRule.Clock

end

#print axioms OPH.PayRule.Clock.phase_creditStep
#print axioms OPH.PayRule.Clock.norm_creditPhase
#print axioms OPH.PayRule.Clock.act_creditStep
#print axioms OPH.PayRule.Clock.iterate_act
#print axioms OPH.PayRule.Clock.credits_probe
#print axioms OPH.PayRule.Clock.probe_mod
#print axioms OPH.PayRule.Clock.flow_three_steps
#print axioms OPH.PayRule.Clock.flow_equal_weights
#print axioms OPH.PayRule.Clock.act_equal_weights
