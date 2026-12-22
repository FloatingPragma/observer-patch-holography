import Mathlib

namespace OPH.MamenasVisser.DaughterRecords

/-- A source that remains hot carries the same one-visit transfer probability.
The statement is about the continuing ensemble with the actual receiver read. -/
theorem survivor_law (q : ℝ) (live : ℕ → ℝ) (start : live 0 = 1)
    (one_visit : ∀ n, live (n+1) = (1-q)*live n) (n : ℕ) :
    live n = (1-q)^n := by
  induction n with
  | zero => simp [start]
  | succ n ih => rw [one_visit, ih, pow_succ]; ring

/-- A registered daughter fraction w among emissions gives its complete first-hit row. -/
theorem first_daughter (q w : ℝ) (live emit : ℕ → ℝ) (start : live 0 = 1)
    (step : ∀ n, live (n+1) = (1-q)*live n)
    (branch : ∀ n, emit n = w*q*live n) (n : ℕ) :
    emit n = w*q*(1-q)^n := by
  rw [branch, survivor_law q live start step n]

theorem recorded_mass (q w : ℝ) (n : ℕ) :
    w*q*(1-q)^n + (1-w)*q*(1-q)^n + (1-q)^(n+1) = (1-q)^n := by ring

theorem eventual_capture (q : ℝ) (positive : 0 < q) (bounded : q ≤ 1) :
    Filter.Tendsto (fun n : ℕ => (1-q)^n) Filter.atTop (nhds 0) :=
  tendsto_pow_atTop_nhds_zero_of_lt_one (by linarith) (by linarith)

theorem mean_from_one_visit (q m : ℝ) (positive : 0 < q)
    (renewal : m = 1+(1-q)*m) : m = 1/q := by
  apply (eq_div_iff (ne_of_gt positive)).mpr
  linarith

/-- The sum of the survivor probabilities is the mean number of positive integer visits.
    Multiplying by the separately clocked advance gives the mean accumulated reading. -/
theorem survivor_tail_duration (q advance : ℝ) (positive : 0 < q) (bounded : q ≤ 1) :
    advance * (∑' n : ℕ, (1-q)^n) = advance / q := by
  rw [tsum_geometric_of_lt_one (by linarith : 0 ≤ 1-q) (by linarith : 1-q < 1)]
  rw [show 1-(1-q) = q by ring, div_eq_mul_inv]

/-- The two detected rays leave complementary energies on every coincident record. -/
theorem energy_record (g : ℝ) (daughterHigh : Bool) :
    (if daughterHigh then 2*g else g) + (if daughterHigh then g else 2*g) = 3*g := by
  cases daughterHigh <;> simp <;> ring

/-- Equal swap-related release amplitudes annul the native negative port. -/
theorem symmetric_dark (a : ℂ) : (a-a)/2 = 0 ∧ (a+a)/2 = a := by
  constructor <;> ring

end OPH.MamenasVisser.DaughterRecords
