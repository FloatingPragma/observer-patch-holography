import Mathlib.Data.ZMod.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset

namespace OPH.MamenasVisser.HistoryCirculation

open scoped BigOperators

/-- A signed cycle balances the two reads of every observed history. The
weighted classes of the dated faces around such a cycle must sum to zero. -/
theorem face_constraint {Appointment History Face : Type*}
    [Fintype Appointment] [Fintype History] [DecidableEq History]
    (enter exit : Appointment → History) (face : Appointment → Face)
    (weight : Appointment → ZMod 3) (read : History → ZMod 3)
    (faceRead : Face → ZMod 3)
    (observed : ∀ a, read (enter a) - read (exit a) = faceRead (face a))
    (balanced : ∀ h, (∑ a, (if enter a = h then weight a else 0)) =
      ∑ a, (if exit a = h then weight a else 0)) :
    ∑ a, weight a * faceRead (face a) = 0 := by
  have regroup (index : Appointment → History) :
      (∑ a, weight a * read (index a)) =
        ∑ h, (∑ a, (if index a = h then weight a else 0)) * read h := by
    simp only [Finset.sum_mul]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun a _ => ?_
    simp only [ite_mul, zero_mul]
    simp [eq_comm]
  simp only [← observed, mul_sub, Finset.sum_sub_distrib]
  rw [regroup enter, regroup exit]
  simp only [balanced, sub_self]

end OPH.MamenasVisser.HistoryCirculation
