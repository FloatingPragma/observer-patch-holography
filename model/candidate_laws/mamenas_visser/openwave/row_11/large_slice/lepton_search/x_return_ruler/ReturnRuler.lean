import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Fin.VecNotation
import Mathlib.Tactic.NormNum

namespace OPH.MamenasVisser.XReturnRuler

open scoped BigOperators

abbrev Port := Fin 12
abbrev Target := Fin 3

def neighbors : Port → Fin 5 → Port :=
  ![![1, 5, 7, 10, 11], ![0, 5, 7, 8, 9], ![3, 4, 6, 10, 11],
    ![2, 4, 6, 8, 9], ![2, 3, 5, 9, 11], ![0, 1, 4, 9, 11],
    ![2, 3, 7, 8, 10], ![0, 1, 6, 8, 10], ![1, 3, 6, 7, 9],
    ![1, 3, 4, 5, 8], ![0, 2, 6, 7, 11], ![0, 2, 4, 5, 10]]

def targets : Target → Port := ![9, 10, 11]

def denominator : Target → ℤ := ![22, 28, 5]

def visits : Target → Port → ℤ :=
  ![![11, 11, 11, 11, 14, 14, 8, 8, 0, 22, 10, 12],
    ![17, 11, 17, 11, 14, 14, 14, 14, 0, 10, 28, 18],
    ![3, 2, 3, 2, 3, 3, 2, 2, 0, 2, 3, 5]]

def nextSum (target : Target) (port : Port) : ℤ :=
  ∑ index : Fin 5, visits target (neighbors port index)

def nextMean (target : Target) (port : Port) : ℚ :=
  (nextSum target port : ℚ) / (5 * (denominator target : ℚ))

/-- Each of the three recorded first-hit laws solves its exact uniform
move problem, grounded at the initial marked port and its receiver. -/
theorem first_hit_equations : ∀ (target : Target) (port : Port),
    5 * visits target port =
      if port = 8 then 0 else if port = targets target then 5 * denominator target else nextSum target port := by
  decide

theorem normalized_return_ruler :
    nextMean 0 8 = 6 / 11 ∧
    nextMean 0 8 / nextMean 1 8 = 14 / 11 ∧
    nextMean 0 8 / nextMean 2 8 = 15 / 11 := by
  have a : nextSum 0 8 = 60 := by decide
  have b : nextSum 1 8 = 60 := by decide
  have c : nextSum 2 8 = 10 := by decide
  have d : denominator 0 = 22 := by decide
  have e : denominator 1 = 28 := by decide
  have f : denominator 2 = 5 := by decide
  norm_num [nextMean, a, b, c, d, e, f]

inductive Outcome where
  | retrace
  | loop

/-- The terminal port, target mask, moved steps and the two local work
records coincide on the shorter shared record. -/
def coarse (_return : Outcome) : ℕ × ℕ × ℕ × ℤ × ℤ := (8, 1, 4, 0, 0)

def signedCurrent : Outcome → Fin 4 → ℚ
  | .retrace => ![0, 0, 0, 0]
  | .loop => ![1, -1, -1, 1]

def fieldIncrement (arrived : Outcome) : ℚ := (∑ i, (signedCurrent arrived i)^2) / 2

theorem different_field :
    fieldIncrement .retrace = 0 ∧ fieldIncrement .loop = 2 := by
  norm_num [fieldIncrement, signedCurrent, Fin.sum_univ_succ]

/-- The shorter record loses which closed signed-current path occurred. -/
theorem no_coarse_work_decoder :
    ¬ ∃ read : (ℕ × ℕ × ℕ × ℤ × ℤ) → ℚ, ∀ r, read (coarse r) = fieldIncrement r := by
  rintro ⟨read, agrees⟩
  have a := agrees .retrace
  have b := agrees .loop
  rw [different_field.1] at a
  rw [different_field.2] at b
  have impossible : (0 : ℚ) = 2 := a.symm.trans b
  norm_num at impossible

end OPH.MamenasVisser.XReturnRuler
