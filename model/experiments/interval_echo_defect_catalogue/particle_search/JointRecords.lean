import Mathlib.Tactic

namespace OPH.ParticleSearch

/-- Equal receiver laws give chance accuracy for every decision based on the
record, when the two source preparations are equally likely. -/
theorem equal_record_accuracy {R : Type*} [Fintype R]
    (p q answerFirst : R → ℝ) (equal : ∀ r, p r = q r) (total : ∑ r, p r = 1) :
    (∑ r, (p r * answerFirst r + q r * (1 - answerFirst r))) / 2 = 1 / 2 := by
  have point (r : R) : p r * answerFirst r + q r * (1 - answerFirst r) = p r := by
    rw [← equal r]
    ring
  simp_rw [point]
  rw [total]

/-- Count the opposite-sign nearest-neighbour readings once per directed edge
of a periodic guide. Each excess can meet at most two vacancies. -/
theorem opposite_bond_cap {ι : Type*} [Fintype ι]
    (step : Equiv.Perm ι) (q : ι → ℤ) :
    (∑ i, (if (q i = 1 ∧ q (step i) = -1) ∨ (q i = -1 ∧ q (step i) = 1)
      then 1 else 0 : ℕ)) ≤ 2 * ∑ i, (if q i = 1 then 1 else 0 : ℕ) := by
  let excess (i : ι) : ℕ := if q i = 1 then 1 else 0
  have edge (i : ι) : (if (q i = 1 ∧ q (step i) = -1) ∨
      (q i = -1 ∧ q (step i) = 1) then 1 else 0 : ℕ) ≤
      excess i + excess (step i) := by
    dsimp [excess]
    split_ifs <;> omega
  calc
    _ ≤ ∑ i, (excess i + excess (step i)) := Finset.sum_le_sum fun i _ => edge i
    _ = 2 * ∑ i, excess i := by
      rw [Finset.sum_add_distrib, Equiv.sum_comp step excess, two_mul]

/-- Sum of the probabilities to match two antipodal test inputs, in units
of this replacement branch's mean acceptance. -/
noncomputable def antipodalCorrect (effectAxis outputAxis : ℝ) : ℝ :=
  ((1 + effectAxis) * (1 + outputAxis) + (1 - effectAxis) * (1 - outputAxis)) / 2

/-- A measure-and-prepare branch with one calibrated input qubit returns
at most two thirds correct per acceptance on the six equiprobable Pauli
inputs. The acceptance effect can depend on the input polarization. -/
theorem six_state_replacement_ceiling (w a b c x y z : ℝ) (hw : 0 ≤ w)
    (effect : a^2 + b^2 + c^2 ≤ 1) (output : x^2 + y^2 + z^2 ≤ 1) :
    w * (antipodalCorrect a x + antipodalCorrect b y + antipodalCorrect c z) / 6
      ≤ (2 / 3) * w := by
  have dot : a*x + b*y + c*z ≤ 1 := by
    nlinarith [sq_nonneg (a-x), sq_nonneg (b-y), sq_nonneg (c-z)]
  have bound : antipodalCorrect a x + antipodalCorrect b y + antipodalCorrect c z ≤ 4 := by
    unfold antipodalCorrect
    linarith
  linarith [mul_le_mul_of_nonneg_left bound hw]

end OPH.ParticleSearch
