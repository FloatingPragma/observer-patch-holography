import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Scalar checks for the two-rim aperture. Chart incidence, local charge closure,
the absence of previous exterior differences and linear field propagation are
external inputs. The last theorem uses only the four local evolution equations
of a field difference with opposite inner rim values.
-/
namespace ReciprocalSeam.TwoRims
set_option autoImplicit false

/-- Before leakage, the exterior readings detect both shared magnetic changes. -/
theorem quiet {u v b₂ b₃ : ℝ}
    (tap₂₃ : u = (b₂ - b₃) / 3) (tap₃₇ : v = b₂ / 3) (u0 : u = 0) (v0 : v = 0) :
    b₂ = 0 ∧ b₃ = 0 := by
  constructor <;> linarith

/-- One bridge, two directed rings. Each local equation is divergence zero.
The last owner equation is redundant because the sum vanishes. -/
theorem turns (a b c d e f g i j k l m z : ℝ)
    (h₀ : a - f = 0) (h₁ : b - a = 0) (h₂ : c - b = 0) (h₃ : d - c = 0)
    (h₄ : e - d - z = 0) (h₅ : f - e = 0)
    (h₆ : g - m = 0) (h₇ : i - g = 0) (h₈ : j - i = 0) (h₉ : k - j = 0)
    (h₁₀ : l - k = 0) (_h₁₁ : m - l + z = 0) :
    z = 0 ∧ b = a ∧ c = a ∧ d = a ∧ e = a ∧ f = a ∧
    i = g ∧ j = g ∧ k = g ∧ l = g ∧ m = g := by
  repeat' first | constructor | linarith

/-- Magnetic fields on the two shared faces after a balanced electric launch. -/
theorem pair (p q : ℝ) :
    ((5*(p+q)/57 - (p+q)/3)/3, (5*(p+q)/57)/3) =
    (-(14:ℝ)/171*(p+q), 5/171*(p+q)) := by
  apply Prod.ext <;> simp only <;> ring

/-- Free evolution on two opposite six-edge rims with a common environment.
Five plus one links on each rim feed the shared faces. -/
theorem invisible (a b c d : ℕ → ℝ)
    (e : a 0 + b 0 = 0) (m : c 0 + d 0 = 0)
    (mc : ∀ n, c (n+1) = c n - 2 * a n)
    (md : ∀ n, d (n+1) = d n - 2 * b n)
    (ea : ∀ n, a (n+1) = a n + c (n+1)/3)
    (eb : ∀ n, b (n+1) = b n + d (n+1)/3) :
    ∀ n, a n + b n = 0 ∧ c n + d n = 0 ∧ 5*a n + 5*b n = 0 := by
  intro n
  induction n with
  | zero => exact ⟨e, m, by linarith⟩
  | succ n ih =>
    have hm : c (n+1) + d (n+1) = 0 := by linarith [mc n, md n, ih.1, ih.2.1]
    have he : a (n+1) + b (n+1) = 0 := by linarith [ea n, eb n, ih.1]
    exact ⟨he, hm, by linarith⟩

assert_no_sorry quiet
assert_no_sorry turns
assert_no_sorry pair
assert_no_sorry invisible
end ReciprocalSeam.TwoRims
