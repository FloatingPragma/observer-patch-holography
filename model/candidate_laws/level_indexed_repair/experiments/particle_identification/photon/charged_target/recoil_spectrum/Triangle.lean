import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/-! Reciprocal-energy triangle. Row and column offsets may differ arbitrarily.
The physical input is a common reciprocal-energy scale and a single positive
target mass per outgoing port, with reciprocal angular factors and unit
diagonal. No individual angular factor needs to be measured for this test. -/

namespace RecoilSpectrum.Triangle

abbrev Port := Fin 3

def contrast (K : Port → Port → ℝ) (i j : Port) : ℝ :=
  K i i + K j j - K i j - K j i

def loop (K : Port → Port → ℝ) : ℝ :=
  K 0 1 + K 1 2 + K 2 0 - K 1 0 - K 2 1 - K 0 2

noncomputable def asym (x y : ℝ) : ℝ := (y - x) / (x + y)

structure Calibration (K : Port → Port → ℝ) where
  mass : Port → ℝ
  pos : ∀ i, 0 < mass i
  row : Port → ℝ
  col : Port → ℝ
  cosine : Port → Port → ℝ
  reciprocal : ∀ i j, cosine i j = cosine j i
  self : ∀ i, cosine i i = 1
  reading : ∀ i j, K i j = row i + col j + (1 + cosine i j) / mass j

variable {K : Port → Port → ℝ}

private noncomputable def offset (C : Calibration K) (i : Port) : ℝ :=
  C.row i - C.col i - 2 / C.mass i

private theorem edge (C : Calibration K) (i j : Port) :
    K i j - K j i =
      contrast K i j * asym (C.mass i) (C.mass j) + (offset C i - offset C j) := by
  have hi := (C.pos i).ne'
  have hj := (C.pos j).ne'
  have hs := (add_pos (C.pos i) (C.pos j)).ne'
  unfold contrast asym offset
  simp only [C.reading, C.self, ← C.reciprocal i j]
  field_simp [hi, hj, hs]
  ring

/-- The three observable four-reading contrasts determine the offset-free loop
given the three target mass ratios, with no angular factors remaining. -/
theorem loop_eq (C : Calibration K) :
    loop K = contrast K 0 1 * asym (C.mass 0) (C.mass 1) +
      contrast K 1 2 * asym (C.mass 1) (C.mass 2) +
      contrast K 2 0 * asym (C.mass 2) (C.mass 0) := by
  unfold loop
  linear_combination edge C 0 1 + edge C 1 2 + edge C 2 0

theorem cyclic_asym (x y z : ℝ) (hx : 0 < x) (hy : 0 < y) (hz : 0 < z) :
    asym x y + asym y z + asym z x =
      ((y - x) * (z - y) * (z - x)) / ((x + y) * (y + z) * (z + x)) := by
  unfold asym
  field_simp [(add_pos hx hy).ne', (add_pos hy hz).ne', (add_pos hz hx).ne']
  ring

/-- With a common nonzero contrast, a null loop is equivalent to a repeated
mass. For distinct masses the sign of the loop also tests their cyclic order. -/
theorem loop_zero_iff_tie (C : Calibration K) {d : ℝ} (hd : d ≠ 0)
    (h01 : contrast K 0 1 = d) (h12 : contrast K 1 2 = d)
    (h20 : contrast K 2 0 = d) :
    loop K = 0 ↔ C.mass 0 = C.mass 1 ∨ C.mass 1 = C.mass 2 ∨ C.mass 0 = C.mass 2 := by
  rw [loop_eq C, h01, h12, h20, ← mul_add, ← mul_add,
      cyclic_asym _ _ _ (C.pos 0) (C.pos 1) (C.pos 2)]
  have hden : (C.mass 0 + C.mass 1) * (C.mass 1 + C.mass 2) *
      (C.mass 2 + C.mass 0) ≠ 0 :=
    (mul_pos (mul_pos (add_pos (C.pos 0) (C.pos 1)) (add_pos (C.pos 1) (C.pos 2)))
      (add_pos (C.pos 2) (C.pos 0))).ne'
  simp only [mul_eq_zero, div_eq_zero_iff, hd, hden, false_or, or_false, sub_eq_zero]
  grind

/-- If the A→B cell rises by b and the B→A cell falls by a, these are the
changes in the loop and the AB contrast. No two positive masses allow the
resulting identity if each output registers a positive change on its own scale. -/
theorem oppositeCellChanges {a b m n : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hm : 0 < m) (hn : 0 < n) :
    a + b ≠ (a - b) * ((n - m) / (m + n)) := by
  intro h
  have hden : m + n ≠ 0 := (add_pos hm hn).ne'
  field_simp [hden] at h
  have positive : 0 < 2 * (a * m + b * n) :=
    mul_pos (by norm_num) (add_pos (mul_pos ha hm) (mul_pos hb hn))
  have zero : 2 * (a * m + b * n) = 0 := by linear_combination h
  exact positive.ne' zero

end RecoilSpectrum.Triangle
