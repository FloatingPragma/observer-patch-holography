import Mathlib.Data.Fintype.Fin
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith

/-! A fixed six-outlet reader gives one real value to each double count
vector. The experiments identify the five equal-count pairs. Repeated-pulse
additivity of the instrument (or its calibration error) is a hypothesis. -/
namespace OPH.ExchangedSources

/-- The first argument is the observed double reading. The two single
readings use distinct outlets. All errors are in the common meter unit. -/
def PairError (measured x y tolerance : ℝ) : Prop :=
  |2 * x - measured| ≤ tolerance ∧ |2 * y - measured| ≤ tolerance

theorem adjacent {measured x y a : ℝ} (h : PairError measured x y a) :
    |x - y| ≤ a := by
  rcases h with ⟨hx, hy⟩
  rw [abs_le] at hx hy ⊢
  constructor <;> linarith

/-- Indices 0..5 denote physical outlets 32..37. A fresh single from any
of the 38 enrolled sources hits one of these six outlets. -/
theorem all_singles (q : Fin 6 → ℝ) (d : Fin 5 → ℝ) {a : ℝ} (ha : 0 ≤ a)
    (c0 : PairError (d 0) (q 2) (q 3) a)
    (c1 : PairError (d 1) (q 3) (q 1) a)
    (c2 : PairError (d 2) (q 2) (q 0) a)
    (c3 : PairError (d 3) (q 3) (q 5) a)
    (c4 : PairError (d 4) (q 2) (q 4) a) (j : Fin 6) :
    |q j - q 2| ≤ 2 * a := by
  have e0 := abs_le.mp (adjacent c0)
  have e1 := abs_le.mp (adjacent c1)
  have e2 := abs_le.mp (adjacent c2)
  have e3 := abs_le.mp (adjacent c3)
  have e4 := abs_le.mp (adjacent c4)
  rcases e0 with ⟨h01,h02⟩
  rcases e1 with ⟨h11,h12⟩
  rcases e2 with ⟨h21,h22⟩
  rcases e3 with ⟨h31,h32⟩
  rcases e4 with ⟨h41,h42⟩
  have values : j = 0 ∨ j = 1 ∨ j = 2 ∨ j = 3 ∨ j = 4 ∨ j = 5 := by
    fin_cases j <;> decide
  rcases values with hj | hj | hj | hj | hj | hj <;> rw [hj, abs_le] <;> constructor <;> linarith

end OPH.ExchangedSources
