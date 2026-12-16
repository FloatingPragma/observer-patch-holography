import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Six round trips in three local clocks. Repeated directed displacements
and the aperture identifications are inputs. Each sender can have its own
constant time per write. No synchronization of origins is used. -/

namespace ReciprocalSeam.ThreeHomes

/-- d, e, f are sender delays and a, b, c mirror delays. The three
round-trip values u, v, w may depend on the full displacement. -/
def Fits (cD cE cF d e f a b c u v w da db ec ea fb fc : ℝ) : Prop :=
  cD * da = d + a + u ∧ cD * db = d + b + v ∧
  cE * ec = e + c + v ∧ cE * ea = e + a + w ∧
  cF * fb = f + b + w ∧ cF * fc = f + c + u

/-- Six separate errors on elapsed write counts, before rate conversion. -/
def Within (ε da db ec ea fb fc : ℝ) : Prop :=
  |da - 4| ≤ ε ∧ |db - 4| ≤ ε ∧ |ec - 4| ≤ ε ∧
  |ea - 4| ≤ ε ∧ |fb - 2| ≤ ε ∧ |fc - 4| ≤ ε

variable {cD cE cF d e f a b c u v w da db ec ea fb fc ε : ℝ}

theorem cancel (h : Fits cD cE cF d e f a b c u v w da db ec ea fb fc) :
    cD * (da - db) + cE * (ec - ea) + cF * (fb - fc) = 0 := by
  obtain ⟨h₁, h₂, h₃, h₄, h₅, h₆⟩ := h
  rw [mul_sub, mul_sub, mul_sub, h₁, h₂, h₃, h₄, h₅, h₆]
  ring

theorem exact_exclusion (hf : 0 < cF) :
    ¬ Fits cD cE cF d e f a b c u v w 4 4 4 4 2 4 := by
  intro h
  linarith [cancel h]

theorem error_floor (hd : 0 < cD) (he : 0 < cE) (hf : 0 < cF)
    (h : Fits cD cE cF d e f a b c u v w da db ec ea fb fc)
    (bounds : Within ε da db ec ea fb fc) :
    cF / (cD + cE + cF) ≤ ε := by
  obtain ⟨h₁, h₂, h₃, h₄, h₅, h₆⟩ := bounds
  rw [div_le_iff₀ (add_pos (add_pos hd he) hf)]
  linarith only [cancel h,
    mul_le_mul_of_nonneg_left (abs_le.mp h₁).2 hd.le,
    mul_le_mul_of_nonneg_left (abs_le.mp h₂).1 hd.le,
    mul_le_mul_of_nonneg_left (abs_le.mp h₃).2 he.le,
    mul_le_mul_of_nonneg_left (abs_le.mp h₄).1 he.le,
    mul_le_mul_of_nonneg_left (abs_le.mp h₅).2 hf.le,
    mul_le_mul_of_nonneg_left (abs_le.mp h₆).1 hf.le]

/-- The one-third-write bound for equal clocks is attained with all
nine delay and travel terms positive in this additive model. -/
theorem equal_clock_witness :
    Fits 1 1 1 (7/3) (5/3) 1 1 (1/3) (5/3) 1 1 1
      (13/3) (11/3) (13/3) (11/3) (7/3) (11/3) ∧
    Within (1/3) (13/3) (11/3) (13/3) (11/3) (7/3) (11/3) := by
  norm_num [Fits, Within, abs_le]

assert_no_sorry cancel
assert_no_sorry exact_exclusion
assert_no_sorry error_floor
assert_no_sorry equal_clock_witness

end ReciprocalSeam.ThreeHomes
