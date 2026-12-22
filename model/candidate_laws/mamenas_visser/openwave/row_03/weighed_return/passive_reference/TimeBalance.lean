import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic

namespace OPH.MamenasVisser.WeighedReturn.Passive

/-- For a swap of any two resolved labels to conserve source plus store
energy, their two energy assignments must agree up to one constant. This
is sufficient to use the calibrated storage ruler as a rest calorimeter. -/
theorem swap_energy_balance_iff {ι : Type*} (o : ι) (e f : ι → ℝ) :
    (∀ i j, e i + f j = e j + f i) ↔ ∀ i, e i - e o = f i - f o := by
  constructor
  · intro h i
    linarith [h i o]
  · intro h i j
    linarith [h i, h j]

/-- For nonzero store phases a clock-balanced label exchange tests the
ratios of completed-word phases of the two material slots. -/
theorem swap_word_balance_iff {ι : Type*} (o : ι) (u v : ι → ℂ)
    (reg : v o ≠ 0) :
    (∀ i j, u i * v j = u j * v i) ↔ ∀ i, u i = (u o / v o) * v i := by
  constructor
  · intro h i
    have hi := h i o
    field_simp [reg]
    linear_combination hi
  · intro h i j
    rw [h i,h j]
    ring

/-- The selective switch between two energy lifts inserts an unobservable
whole rotation in the completed word, also at every later integer stop. -/
theorem one_word_alias (x : ℂ) (n : ℕ) :
    Complex.exp (x + 2*(Real.pi : ℂ)*Complex.I)^n = Complex.exp x ^ n := by
  rw [Complex.exp_add, Complex.exp_two_pi_mul_I, mul_one]

/-- For arbitrary calibrated energy and a cold store, a complete retained
comparison halves the remaining source excess. The total released by n
native comparisons follows at any exposure and for any unfiltered input. -/
theorem retained_cold_excess (left : ℕ → ℝ) (half : ∀ n, left (n+1) = left n / 2)
    (n : ℕ) : left n = left 0 * (1/2 : ℝ)^n := by
  induction n with
  | zero => simp
  | succ n ih => rw [half, ih, pow_succ]; ring

end OPH.MamenasVisser.WeighedReturn.Passive
