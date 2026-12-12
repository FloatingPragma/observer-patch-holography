import Mathlib.Analysis.Normed.Ring.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NoncommRing
import Mathlib.Util.AssertNoSorry

/-! Two collective energies and a finite bound for comparison with the full release. -/
namespace OPH.ReciprocalSeam.Pentagon

/-- The LEFT and RIGHT common amplitudes see both permitted exchanges. -/
noncomputable def act (a b x y : ℝ) := (52*x - (a*y + b*y)/2, 52*y - (b*x + a*x)/2)

theorem even_mode (a b x : ℝ) :
    act a b x x = ((52-(a+b)/2)*x, (52-(a+b)/2)*x) := by
  unfold act
  congr 1 <;> ring

theorem odd_mode (a b x : ℝ) :
    act a b x (-x) = ((52+(a+b)/2)*x, -(52+(a+b)/2)*x) := by
  unfold act
  congr 1 <;> ring

/-- Unresolved angular orientations lose neither part of the pair energy
when a random location is used for the same exchange and its readout. -/
theorem local_gap (a b : ℝ) :
    (52 + a/2) - (52 - a/2) = a ∧
    (52 + (a+b)/2) - (52 - (a+b)/2) = a+b := by
  constructor <;> ring

section
variable {A : Type*} [NormedRing A]

/-- P includes the reduced system. The one-step correction C removes
the nonresonant part of the first-order defect. -/
theorem correct (F B D P C R : A)
    (e : F*P - P*B = (1-D)*C + R) :
    F*(P+C) - (P+C)*B = R + (F-D)*C + C*(1-B) := by
  rw [mul_add F]
  rw [show F*P = (1-D)*C + R + P*B from sub_eq_iff_eq_add.mp e]
  noncomm_ring

/-- Telescope an approximation between two evolutions. Isometries are
needed only on the two sides used here. -/
theorem propagate (F B J : A) (d : ℝ) (step : ‖F*J - J*B‖ ≤ d)
    (left : ∀ X : A, ‖F*X‖ ≤ ‖X‖) (right : ∀ (X : A) (n : ℕ), ‖X*B^n‖ ≤ ‖X‖)
    (n : ℕ) : ‖F^n*J - J*B^n‖ ≤ n*d := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [show F^(n+1)*J - J*B^(n+1) =
       F*(F^n*J - J*B^n) + (F*J - J*B)*B^n by
        rw [pow_succ' F, pow_succ' B]
        noncomm_ring]
    refine (norm_add_le _ _).trans ?_
    push_cast
    linarith [left (F^n*J - J*B^n), right (F*J - J*B) n]

theorem finite_error (F B P C : A) (d : ℝ)
    (step : ‖F*(P+C) - (P+C)*B‖ ≤ d)
    (left : ∀ X : A, ‖F*X‖ ≤ ‖X‖)
    (right : ∀ (X : A) (n : ℕ), ‖X*B^n‖ ≤ ‖X‖)
    (n : ℕ) : ‖F^n*P - P*B^n‖ ≤ n*d + 2*‖C‖ := by
  have lc : ∀ k : ℕ, ‖F^k*C‖ ≤ ‖C‖ := by
    intro k
    induction k with
    | zero => simp
    | succ k h =>
      rw [pow_succ', mul_assoc]
      exact (left _).trans h
  rw [show F^n*P - P*B^n = (F^n*(P+C) - (P+C)*B^n) + (C*B^n - F^n*C)
    by noncomm_ring]
  refine (norm_add_le _ _).trans ?_
  linarith [propagate F B (P+C) d step left right n, norm_sub_le (C*B^n) (F^n*C),
    right C n, lc n]
end

assert_no_sorry even_mode
assert_no_sorry odd_mode
assert_no_sorry local_gap
assert_no_sorry correct
assert_no_sorry propagate
assert_no_sorry finite_error
end OPH.ReciprocalSeam.Pentagon
