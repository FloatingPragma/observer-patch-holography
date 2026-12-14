import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Local phase calibration for the equal-charge exchange.
The pair reference assigns probabilities per even and odd outcome.
No identification between modular action on different pairs is assumed. -/

namespace ReciprocalSeam.PairClock

noncomputable def gap (p : ℝ) := Real.log ((1-p)/(2*p))

theorem odd_gap {p : ℝ} (hp : 0 < p) (h : p < 1/3) :
    0 < gap p ∧
    -Real.log (p/3) - (-Real.log ((1-p)/6)) = gap p := by
  have hi : 0 < 1-p := by linarith
  constructor
  · apply Real.log_pos
    apply (lt_div_iff₀ (by linarith : 0 < 2*p)).2
    linarith
  · have e : (1-p)/(2*p) = ((1-p)/6)/(p/3) := by
      field_simp
      ring
    unfold gap
    rw [e, Real.log_div (ne_of_gt (div_pos hi (by norm_num)))
        (ne_of_gt (div_pos hp (by norm_num)))]
    ring

/-- The measured odd/even log ratio times the local modular increment
gives the exchange angle, also for fractional exposures. -/
theorem angle {p : ℝ} (hp : 0 < p) (h : p < 1/3) (t : ℝ) :
    t / gap p * (-Real.log (p/3) - (-Real.log ((1-p)/6))) = t := by
  rw [(odd_gap hp h).2, div_mul_cancel₀ _ (odd_gap hp h).1.ne']

theorem phase {p : ℝ} (hp : 0 < p) (h : p < 1/3) :
    Complex.exp (-((((Real.pi/2) / gap p *
      (-Real.log (p/3) - (-Real.log ((1-p)/6))) : ℝ) : ℂ) * Complex.I)) =
      -Complex.I := by
  rw [angle hp h, Complex.ofReal_div, Complex.ofReal_ofNat, Complex.exp_neg,
    Complex.exp_pi_div_two_mul_I, Complex.inv_I]

/-- Replace the odd relative phase in each gate. The order can be arbitrary
but must be the same on both sides. Idle records use an identity gate. -/
theorem ordered {α β : Type*} (applyGate : α → ℂ → β → β) (p : α → ℝ)
    (good : ∀ i, 0 < p i ∧ p i < 1/3)
    (history : List α) (init : β) :
    history.foldl (fun x i => applyGate i
      (Complex.exp (-((((Real.pi/2) / gap (p i) *
        (-Real.log (p i/3) - (-Real.log ((1-p i)/6))) : ℝ) : ℂ) * Complex.I))) x)
      init =
    history.foldl (fun x i => applyGate i (-Complex.I) x) init := by
  induction history generalizing init with
  | nil => rfl
  | cons i is ih =>
    simp only [List.foldl_cons, phase (good i).1 (good i).2]
    exact ih _

assert_no_sorry odd_gap
assert_no_sorry phase
assert_no_sorry ordered
#print axioms ordered

end ReciprocalSeam.PairClock
