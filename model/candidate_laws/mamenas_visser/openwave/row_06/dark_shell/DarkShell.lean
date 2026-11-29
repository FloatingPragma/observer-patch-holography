import Mathlib.Tactic

namespace OPH.MamenasVisser.DarkShell

/-- Exact probability that a sharp antisymmetric read terminates a positive amplitude path. -/
theorem pair_loss (a b : ℝ) :
    a^2 + b^2 - 2 * ((a+b)/2)^2 = (a-b)^2/2 := by ring

/-- After postselection the probability of any future loss is at most
    one minus the conserved symmetric weight divided by the release weight. -/
theorem conditional_tail (remaining initial floorWeight : ℝ)
    (positive : 0 < initial) (lower : floorWeight ≤ remaining) :
    (initial-remaining)/initial ≤ 1-floorWeight/initial := by
  apply (div_le_iff₀ positive).2
  field_simp [ne_of_gt positive]
  linarith

/-- Every finite positive-edge average has dyadic coefficients. Equalizing one deposit
    would make each unnormalized entry 1/12 and hence twelve divide a power of two. -/
theorem no_exact_dyadic_twelve (n : ℕ) : ¬ 12 ∣ 2^n := by
  intro h
  have h3 : (3:ℕ) ∣ 2^n := dvd_trans (by decide : (3:ℕ) ∣ 12) h
  exact (by decide : ¬ (3:ℕ) ∣ 2) ((by decide : Nat.Prime 3).dvd_of_dvd_pow h3)

/-- The two oriented surface coefficients identify the uniform and centered dipole strengths. -/
theorem surface_fit (u d r t : ℝ) (hr : r = u + 2*d) (ht : t = u-d) :
    u = (r+2*t)/3 ∧ d = (r-t)/3 := by constructor <;> linarith

end OPH.MamenasVisser.DarkShell
