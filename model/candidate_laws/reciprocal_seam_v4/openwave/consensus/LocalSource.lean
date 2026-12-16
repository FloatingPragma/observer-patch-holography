import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! One real wave at a common observer. Inputs are f = a, ∂t f = b,
|∇f|² = G and ∂t² f = Δf = c, with a common radius R and normalization p.
The small-ball expansion and its remainder bounds are hypotheses. -/

namespace ReciprocalSeam.LocalSource
noncomputable section

def L0 (a c G R : ℝ) := R^2*a^2 + R^4*(a*c+G)/3
def L2 (a b c G R : ℝ) := R^4*(b^2 + G/3 - 2*a*c/3)

def predicted (m : ℕ) (p u v : ℝ) :=
  (1-1/(m:ℝ))*(4*p/3)*u + (1-1/(m:ℝ)^3)*(4*p/15)*v

def bulk (y₂ y₄ : ℝ) := 32/21*(3*y₂ - 2*y₄)

def density (ξ a b c G : ℝ) := (b^2+G)/2 - 2*ξ*(a*c+G)
def T00 (a b c G : ℝ) := (b^2+G)/2 - (a*c+G)/3

variable {a b c G R p ξ y₂ y₄ e₂ e₄ ε₂ ε₄ : ℝ}

/-- The two readings eliminate the entire common first coefficient. -/
theorem cancel (p u v e₂ e₄ : ℝ) :
    bulk (predicted 2 p u v + e₂) (predicted 4 p u v + e₄) =
      4*p/15*v + bulk e₂ e₄ := by
  unfold bulk predicted
  push_cast
  ring

theorem source (two : y₂ = predicted 2 p (L0 a c G R) (L2 a b c G R) + e₂)
    (four : y₄ = predicted 4 p (L0 a c G R) (L2 a b c G R) + e₄) :
    bulk y₂ y₄ = 8*p*R^4/15 * T00 a b c G + bulk e₂ e₄ := by
  rw [two, four, cancel]
  unfold L2 T00
  ring

theorem amplified (h₂ : |e₂| ≤ ε₂) (h₄ : |e₄| ≤ ε₄) :
    |bulk e₂ e₄| ≤ 32/21*(3*ε₂+2*ε₄) := by
  unfold bulk
  rw [abs_mul, abs_of_pos (show (0:ℝ) < 32/21 by norm_num)]
  apply mul_le_mul_of_nonneg_left _ (by norm_num)
  apply (abs_sub _ _).trans
  rw [abs_mul, abs_mul, abs_of_pos (show (0:ℝ) < 3 by norm_num),
    abs_of_pos (show (0:ℝ) < 2 by norm_num)]
  linarith only [h₂, h₄]

/-- Exact equality in the amplification bound for opposite errors. -/
theorem sharp (ε₂ ε₄ : ℝ) : bulk ε₂ (-ε₄) = 32/21*(3*ε₂+2*ε₄) := by
  unfold bulk
  ring

/-- An input with a*c+G = 0 has no power to identify the coupling. -/
theorem agreement :
    density ξ a b c G = T00 a b c G ↔ ξ = 1/6 ∨ a*c+G = 0 := by
  have diff : T00 a b c G - density ξ a b c G = (ξ-1/6)*(a*c+G)*2 := by
    unfold T00 density
    ring
  rw [eq_comm, ← sub_eq_zero, diff, mul_eq_zero, mul_eq_zero, sub_eq_zero]
  simp

theorem unique (sensitive : a*c+G ≠ 0)
    (fit : density ξ a b c G = T00 a b c G) : ξ = 1/6 :=
  (agreement.mp fit).resolve_right sensitive

/-- A candidate fitting the measured bulk up to δ must satisfy this
bound even when the two expansion errors are arbitrarily correlated. -/
theorem resolution {δ : ℝ}
    (two : y₂ = predicted 2 p (L0 a c G R) (L2 a b c G R) + e₂)
    (four : y₄ = predicted 4 p (L0 a c G R) (L2 a b c G R) + e₄)
    (h₂ : |e₂| ≤ ε₂) (h₄ : |e₄| ≤ ε₄)
    (fit : |bulk y₂ y₄ - 8*p*R^4/15 * density ξ a b c G| ≤ δ) :
    |16*p*R^4/15| * |a*c+G| * |ξ-1/6| ≤ δ + 32/21*(3*ε₂+2*ε₄) := by
  have diff : 16*p*R^4/15 * (a*c+G) * (ξ-1/6) =
      (bulk y₂ y₄ - 8*p*R^4/15 * density ξ a b c G) - bulk e₂ e₄ := by
    rw [source two four]
    unfold T00 density
    ring
  rw [← abs_mul, ← abs_mul, diff]
  exact (abs_sub _ _).trans (add_le_add fit (amplified h₂ h₄))

assert_no_sorry cancel
assert_no_sorry source
assert_no_sorry amplified
assert_no_sorry sharp
assert_no_sorry agreement
assert_no_sorry unique
assert_no_sorry resolution

end
end ReciprocalSeam.LocalSource
