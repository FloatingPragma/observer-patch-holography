import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The optical pilot and the odd-exchange meter. -/
namespace OPH.ReciprocalSeam.PhaseSource

open Matrix Real
variable {ι : Type} [Fintype ι] [DecidableEq ι]

/-- With T = 2I − h² C A⁻¹ Cᵀ this is the time integral of the
electric seam record after a unit impulse, divided by h. -/
def response (T : Matrix ι ι ℝ) : ℕ → Matrix ι ι ℝ
  | 0 => 0
  | 1 => 1
  | n + 2 => T * response T (n+1) - response T n

theorem commutes (T : Matrix ι ι ℝ) (n : ℕ) :
    T * response T n = response T n * T := by
  match n with
  | 0 => simp [response]
  | 1 => simp [response]
  | n+2 =>
    rw [response, mul_sub, sub_mul, commutes T n, mul_assoc, ← commutes T (n+1)]

/-- Reading the field of a unit exit write at the station is sufficient
to determine the incident phase on that exit. -/
theorem reciprocal (T : Matrix ι ι ℝ) (h : Tᵀ = T) (n : ℕ) :
    (response T n)ᵀ = response T n := by
  match n with
  | 0 => simp [response]
  | 1 => simp [response]
  | n+2 =>
    rw [response, transpose_sub, transpose_mul, reciprocal T h (n+1),
      reciprocal T h n, h, commutes T (n+1)]

/-- Imaginary part of a rotated complex transition amplitude. -/
noncomputable def current (x y a : ℝ) := x * sin a + y * cos a

/-- Separate dark odd probabilities give d − x, with x the real
coherence. Opposite marked tours eliminate the imaginary quadrature,
the population term, and any additional arm-independent current. -/
theorem predict (d x y u v a b c g : ℝ) :
    g * (((b + current x y a) - (b + current x y (-a))) -
         ((c + current u v a) - (c + current u v (-a)))) / 2 =
    -((d-x) - (d-u)) * sin a * g := by
  simp only [current, sin_neg, cos_neg]
  ring

/-- For two mirror-related exits with equal total energy the response
can persist. It vanishes along any reflection-invariant optical pair. -/
theorem mirrored (x a b : ℝ) :
    -(2*x)*a - (-2*x)*b = 2*x*(b-a) := by
  ring

/-- The static linear response depends on the elapsed interval only.
A gated process with a nonzero earlier signal and a contact null cannot
be such a response, even before testing any form for its delay. -/
theorem timing {f : ℕ → ℕ → ℝ} {s d t : ℕ}
    (early : f s (s+t) ≠ 0) (late : f d (d+t) = 0) :
    ¬ ∃ k : ℕ → ℝ, ∀ n l, f n (n+l) = k l := by
  rintro ⟨k,h⟩
  exact early ((h s t).trans ((h d t).symm.trans late))

assert_no_sorry commutes
assert_no_sorry reciprocal
assert_no_sorry predict
assert_no_sorry mirrored
assert_no_sorry timing

end OPH.ReciprocalSeam.PhaseSource
