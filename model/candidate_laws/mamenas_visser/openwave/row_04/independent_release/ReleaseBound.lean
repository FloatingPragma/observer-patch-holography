import Mathlib

namespace OPH.MamenasVisser.IndependentRelease

/-- Once the one-contact operational distance is bounded, no eligible tape
can accumulate more than the sum of its contact errors. -/
theorem contact_telescope (error : ℕ → ℝ) (δ : ℝ) (start : error 0 = 0)
    (step : ∀ n, error (n + 1) ≤ error n + δ) (n : ℕ) :
    error n ≤ (n : ℝ) * δ := by
  induction n with
  | zero => simp [start]
  | succ n ih =>
    calc
      error (n+1) ≤ error n + δ := step n
      _ ≤ (n : ℝ) * δ + δ := by linarith
      _ = ((n+1 : ℕ) : ℝ) * δ := by push_cast; ring

/-- Comparing two independently released copies adds their respective output
distances. The allowed joint readout probability includes the full SWAP POVM. -/
theorem two_copy_read (p ideal a b δ : ℝ) (n : ℕ)
    (first : a ≤ n * δ) (second : b ≤ n * δ)
    (tv : |p - ideal| ≤ a + b) : |p - ideal| ≤ 2 * n * δ := by
  linarith

/-- An actual launch lower bound and an unchanged ideal high-contrast read
imply a positive held read at the original address at the declared threshold. -/
theorem high_remains (p launch lo threshold allowance : ℝ)
    (measured : lo ≤ launch) (excursion : |p - launch| ≤ allowance)
    (margin : threshold < lo - allowance) : threshold < p := by
  have pull := (abs_le.mp excursion).1
  linarith

/-- The same certificate excludes every initially low background port. -/
theorem low_remains (p launch hi threshold allowance : ℝ)
    (measured : launch ≤ hi) (excursion : |p - launch| ≤ allowance)
    (margin : hi + allowance < threshold) : p < threshold := by
  have pull := (abs_le.mp excursion).2
  linarith

end OPH.MamenasVisser.IndependentRelease
