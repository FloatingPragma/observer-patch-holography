import Mathlib.Tactic

/-! Two independently sampled mixtures of the same labelled preparations.
Each reading is a difference from its own starting source, in one common unit. -/
namespace OPH.ReciprocalSeam.WeighThree

theorem mixture_residuals {d₁ d₂ d₃ a b : ℝ}
    (first : 17*a = d₂ + 16*d₃) (second : 34*b = d₁ + 33*d₃) :
    d₃ + d₂/16 = 17*a/16 ∧ d₁ - 33*d₂/16 = 34*b - 561*a/16 := by
  constructor <;> linarith

/-- These two nulls and one ordinary reference suffice for these preparations
even if the response to any different source is nonlinear. -/
theorem two_nulls_and_ordinary {d₁ d₂ d₃ g : ℝ} (ref : d₂ = 8*g)
    (first : d₂ + 16*d₃ = 0) (second : d₁ + 33*d₃ = 0) :
    d₁ = 33*g/2 ∧ d₃ = -g/2 := by
  constructor <;> linarith

/-- Decode an independently measured squared lapse ratio x and radius ratio q
on a static spherical exterior into the dimensionless mass mu/r_inner. -/
theorem mass_from_period {x q u : ℝ} (resolved : x ≠ q)
    (clock : x*(1-2*u) = 1-2*q*u) : u = (x-1)/(2*(x-q)) := by
  apply (eq_div_iff (mul_ne_zero (by norm_num) (sub_ne_zero.mpr resolved))).2
  linarith only [clock]

end OPH.ReciprocalSeam.WeighThree
