import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.NeutralSignRecordBudget

/-- Summing over the unrecorded sign cancels the parity contribution in
each released value of the other sign. This holds on every receiver amplitude. -/
theorem one_sign_records (signal parity : ℂ) :
    (signal + parity) + (signal - parity) = 2 * signal ∧
    (signal - parity) + (signal + parity) = 2 * signal := by
  constructor <;> ring

/-- A parity record keeps the two same-parity terms coherent. Its
unnormalized record intensity is twice that of two separately copied signs. -/
theorem parity_records (signal parity : ℂ) :
    Complex.normSq (2 * (signal + parity)) +
      Complex.normSq (2 * (signal - parity)) =
    2 * (Complex.normSq (signal + parity) + Complex.normSq (signal - parity) +
      Complex.normSq (signal - parity) + Complex.normSq (signal + parity)) := by
  simp [Complex.normSq_apply, Complex.mul_re, Complex.mul_im]
  ring

/-- Normalization of the two contributions from independent sign monitors. -/
theorem monitor_weights (first second : ℝ) :
    (1 + first) * (1 + second) + (1 - first) * (1 - second) =
      2 * (1 + first * second) := by ring

end OPH.MamenasVisser.NeutralSignRecordBudget
