import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Compare the two outcomes of one odd offer, with all other winner
bits and this write's appointment order fixed. Integer division below
gives the lower home the ceiling iff its offer wins. No equality of
future schedules is needed. The electric conclusion assumes the same
incoming field, current loop kick and next opening errors. In particular,
the first write initializes links from the offers themselves. -/

namespace Shuttle.Relays.Influence

def low (win : Bool) (a b : ℤ) : ℤ :=
  if win then (a + b + 1) / 2 else (a + b) / 2

def high (win : Bool) (a b : ℤ) : ℤ := a + b - low win a b

def excess (x y : ℤ) : ℤ := max x 0 + max y 0

/-- The low-wins column starts with one extra unit at the lower home
and one fewer at the higher home. Each column has the same input. -/
theorem launch {a b : ℤ} (odd : (a + b) % 2 = 1) :
    low true a b - low false a b = 1 ∧ high true a b - high false a b = -1 := by
  simp [high, low]
  omega

theorem conserve (win : Bool) (a b : ℤ) :
    low win a b + high win a b = a + b := by
  unfold high
  omega

/-- Each of the two outputs is monotone in the entering sum. -/
theorem monotone (win : Bool) {a b c d : ℤ} (h : a + b ≤ c + d) :
    low win a b ≤ low win c d ∧ high win a b ≤ high win c d := by
  cases win <;> simp [high, low] <;> omega

/-- The two outgoing differences have a common weak sign. -/
theorem positive (win : Bool) (a b c d : ℤ) :
    excess (low win a b - low win c d) (high win a b - high win c d) =
      max (a - c + (b - d)) 0 := by
  unfold excess
  rcases le_total (a + b) (c + d) with h | h
  · obtain ⟨hl, hh⟩ := monotone win h
    rw [max_eq_right (sub_nonpos.mpr hl), max_eq_right (sub_nonpos.mpr hh),
      max_eq_right (by omega : a - c + (b - d) ≤ 0)]
    omega
  · obtain ⟨hl, hh⟩ := monotone win h
    rw [max_eq_left (sub_nonneg.mpr hl), max_eq_left (sub_nonneg.mpr hh),
      max_eq_left (by omega : 0 ≤ a - c + (b - d))]
    unfold high
    omega

/-- The signed difference is conserved. The total positive part and
the magnitude of the negative part each contract. Other homes are
unchanged, so adding their contributions preserves both inequalities. -/
theorem contact (win : Bool) (a b c d : ℤ) :
    let x := low win a b - low win c d
    let y := high win a b - high win c d
    x + y = a - c + (b - d) ∧
    excess x y ≤ excess (a - c) (b - d) ∧
    excess (-x) (-y) ≤ excess (c - a) (d - b) := by
  dsimp only
  refine ⟨by unfold high; omega, ?_, ?_⟩
  · rw [positive]
    unfold excess
    omega
  · rw [neg_sub, neg_sub, positive]
    unfold excess
    omega

/-- A common later offer cannot change either side's signed gain by
more than one when at most one unit of each sign reaches the pair. -/
theorem gain (win : Bool) {a b c d : ℤ}
    (plus : excess (a - c) (b - d) ≤ 1)
    (minus : excess (c - a) (d - b) ≤ 1) :
    |(low win a b - a) - (low win c d - c)| ≤ 1 ∧
    |(high win a b - b) - (high win c d - d)| ≤ 1 := by
  unfold excess at plus minus
  rw [abs_le, abs_le]
  rcases le_total (a + b) (c + d) with h | h
  · have hm := monotone win h
    unfold high at *
    omega
  · have hm := monotone win h
    unfold high at *
    omega

/-- The next opening mean with incoming electric signal E, signed
kick K, signed transfer f and two additive detector errors. -/
noncomputable def opening (E K f lo hi : ℝ) : ℝ :=
  ((E + K + f + lo) + (E + K + f + hi)) / 2

theorem response (E K f g lo hi : ℝ) :
    opening E K f lo hi - opening E K g lo hi = f - g := by
  unfold opening
  linarith

/-- At an edge where the two gain columns differ, a forecast fixed
across the two columns cannot reproduce both common-error readings. -/
theorem fixedForecast (E K lo hi prediction : ℝ) {f g : ℝ} (changed : f ≠ g) :
    ¬ (opening E K f lo hi = prediction ∧ opening E K g lo hi = prediction) := by
  rintro ⟨hf, hg⟩
  apply changed
  have h := response E K f g lo hi
  rw [hf, hg, sub_self] at h
  exact sub_eq_zero.mp h.symm

assert_no_sorry launch
assert_no_sorry conserve
assert_no_sorry monotone
assert_no_sorry positive
assert_no_sorry contact
assert_no_sorry gain
assert_no_sorry response
assert_no_sorry fixedForecast
#print axioms launch
#print axioms conserve
#print axioms monotone
#print axioms positive
#print axioms contact
#print axioms gain
#print axioms response
#print axioms fixedForecast

end Shuttle.Relays.Influence
