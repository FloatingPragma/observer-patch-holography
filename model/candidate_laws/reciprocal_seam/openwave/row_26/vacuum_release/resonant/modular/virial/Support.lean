import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.Virial

/-- Apply to differences of preparations. The two first differences require
the same calibrated coordinate and clock. P is the averaged trace, b the
boundary contribution. The errors include any omitted energy. -/
theorem pressure_bound (q₀ q₁ q₂ q t j₀ j₁ p b e₀ e₁ e₂ : ℝ)
    (first : q₁ - q₀ = 2*t*j₀)
    (second : q₂ - q₁ = 2*t*j₁)
    (momentum : j₁ - j₀ = t*(p-b))
    (h₀ : |q₀-q| ≤ e₀) (h₁ : |q₁-q| ≤ e₁) (h₂ : |q₂-q| ≤ e₂) :
    |2*t^2*(p-b)| ≤ e₀ + 2*e₁ + e₂ := by
  obtain ⟨a,d⟩ := abs_le.mp h₀
  obtain ⟨c,f⟩ := abs_le.mp h₁
  obtain ⟨g,h⟩ := abs_le.mp h₂
  have change := congrArg (fun x : ℝ => 2*t*x) momentum
  dsimp at change
  apply abs_le.mpr
  constructor <;> linarith

assert_no_sorry pressure_bound
end OPH.ReciprocalSeam.Virial
