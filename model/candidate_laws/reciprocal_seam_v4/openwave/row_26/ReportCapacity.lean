import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Joint masses for a first colour and the three possible contact reports.
The time instrument has equal masses on its two mismatch answers at half
exchange. The spatial instrument reverses its ordering on the same input.
These are hypotheses on reports. The conclusions concern distinguishability
with that report alphabet, without any identification of area. -/

namespace ReciprocalSeam.ReportCapacity

structure Row where
  same : ℝ
  yes : ℝ
  extra : ℝ

noncomputable def short (p : Row) : ℝ × ℝ := (p.same + p.extra, p.yes)

def reverse (p : Row) : Row := ⟨p.same, p.extra, p.yes⟩

private theorem recover {p q : Row} (h : short p = short q) (he : p.extra = q.extra) :
    p = q := by
  cases p
  cases q
  simp only [short, Prod.mk.injEq, Row.mk.injEq] at h he ⊢
  exact ⟨by linarith [h.1], h.2, he⟩

variable {ι : Type*}

/-- The entire temporal law follows from the joint short law. Include any
retained settings or spectator reports in the index of a row. -/
theorem temporal {p q : ι → Row}
    (hp : ∀ i, (p i).yes = (p i).extra) (hq : ∀ i, (q i).yes = (q i).extra)
    (reports : ∀ i, short (p i) = short (q i)) : p = q := by
  funext i
  apply recover (reports i)
  rw [← hp i, ← hq i]
  exact congrArg Prod.snd (reports i)

/-- Both orientations are logged, with the preparation held fixed.
The extra answer in one orientation is the yes answer in the other. -/
theorem spatial {p q : ι → Row}
    (forward : ∀ i, short (p i) = short (q i))
    (back : ∀ i, short (reverse (p i)) = short (reverse (q i))) : p = q := by
  funext i
  exact recover (forward i) (congrArg Prod.snd (back i))

/-- A binary decoder that sees only this report has average success one
half for equiprobable messages with identical full laws. -/
theorem guessing {p q : ι → Row} (equal : p = q) (accept : (ι → Row) → ℝ) :
    (accept p + (1 - accept q)) / 2 = 1 / 2 := by
  rw [equal]
  linarith

noncomputable def fullDist (p q : Row) : ℝ :=
  (|p.same - q.same| + |p.yes - q.yes| + |p.extra - q.extra|) / 2

noncomputable def shortDist (p q : Row) : ℝ :=
  (|(short p).1 - (short q).1| + |(short p).2 - (short q).2|) / 2

private theorem row_bound (p q : Row) :
    fullDist p q ≤ shortDist p q + |p.extra - q.extra| := by
  have tri := abs_sub_le (p.same + p.extra) (q.same + q.extra) (q.same + p.extra)
  rw [add_sub_add_right_eq_sub, add_sub_add_left_eq_sub, abs_sub_comm q.extra] at tri
  unfold fullDist shortDist short
  dsimp
  linarith

/-- Each side sums half absolute differences over the entire joint table. -/
theorem temporal_tv [Fintype ι] (p q : ι → Row)
    (hp : ∀ i, (p i).yes = (p i).extra) (hq : ∀ i, (q i).yes = (q i).extra) :
    ∑ i, fullDist (p i) (q i) ≤ 3 * ∑ i, shortDist (p i) (q i) := by
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun i _ => ?_
  have h := row_bound (p i) (q i)
  rw [← hp i, ← hq i] at h
  simp only [shortDist, short] at h ⊢
  linarith [abs_nonneg ((p i).same + (p i).extra - ((q i).same + (q i).extra))]

/-- The orientation is a retained, equiprobable setting. -/
theorem spatial_tv [Fintype ι] (p q : ι → Row) :
    ∑ i, fullDist (p i) (q i) ≤ 3 * ∑ i,
      (shortDist (p i) (q i) + shortDist (reverse (p i)) (reverse (q i))) / 2 := by
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun i _ => ?_
  have h := row_bound (p i) (q i)
  have k := row_bound (reverse (p i)) (reverse (q i))
  simp only [fullDist, shortDist, short, reverse] at h k ⊢
  linarith [abs_nonneg ((p i).same + (p i).extra - ((q i).same + (q i).extra)),
    abs_nonneg ((p i).same + (p i).yes - ((q i).same + (q i).yes))]

assert_no_sorry temporal
assert_no_sorry spatial
assert_no_sorry guessing
assert_no_sorry temporal_tv
assert_no_sorry spatial_tv

end ReciprocalSeam.ReportCapacity
