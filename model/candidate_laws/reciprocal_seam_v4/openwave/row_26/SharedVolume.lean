import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! The finite part of the five-holder volume test.
The shell bound and the measured error budget are independent inputs. -/

namespace ReciprocalSeam.SharedVolume

/-- Ratio of the two measured increments at the allowed tolerances. -/
theorem share {x y : ℝ} (x₀ : 83/1000 < x) (y₀ : 83/1000 < y)
    (close : |x-y| ≤ 162/100000) :
    495/1000 < y/(x+y) ∧ y/(x+y) < 505/1000 := by
  have pos : 0 < x+y := by linarith
  rw [lt_div_iff₀ pos, div_lt_iff₀ pos]
  obtain ⟨h,k⟩ := abs_le.mp close
  constructor <;> linarith

/-- At any shell of the middle ball the intersection of its two
caps is at least that for caps at opposite poles with smaller areas. -/
theorem caps {a b i p q : ℝ}
    (hi : 0 ≤ i) (hu : a+b-i ≤ 1) (hp : p ≤ a) (hq : q ≤ b) :
    max 0 (p+q-1) ≤ i :=
  max_le hi (by linarith)

/-- Inclusion-exclusion within the middle ball. Quantities are fractions
of its total, before final rounding. -/
theorem privateShare {u v triple : ℝ}
    (hu : u < 505/1000) (hv : v < 505/1000) (ht : 56/1000 ≤ triple) :
    46/1000 < 1-u-v+triple := by
  linarith

/-- Any sum of single-holder and nearest-pair costs gives zero
private weight to holders 2,3,4 relative to 1,2,3 and 3,4,5. -/
theorem uncovered (b c d bc cd : ℝ)
    (total : b+c+d+bc+cd = 1)
    (left : b+c+bc < 505/1000) (right : c+d+cd < 505/1000)
    (triple : 56/1000 ≤ c) : False := by
  linarith only [total, privateShare left right triple]

assert_no_sorry share
assert_no_sorry caps
assert_no_sorry privateShare
assert_no_sorry uncovered

end ReciprocalSeam.SharedVolume
