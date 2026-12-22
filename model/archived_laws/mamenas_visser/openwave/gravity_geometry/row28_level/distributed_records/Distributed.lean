import Mathlib

namespace MV.DistributedRecords

variable {Vertex : Type*}

/-- Terminal cell of a registered path. -/
def terminal (a : Vertex) : List Vertex → Vertex
  | [] => a
  | b :: path => terminal b path

/-- Change of a single cell tag integrated along successively shared gates. -/
def integrated (tag : Vertex → ZMod 2) (a : Vertex) : List Vertex → ZMod 2
  | [] => 0
  | b :: path => tag b - tag a + integrated tag b path

theorem integrated_eq (tag : Vertex → ZMod 2) (a : Vertex) (path : List Vertex) :
    integrated tag a path = tag (terminal a path) - tag a := by
  induction path generalizing a with
  | nil => simp [integrated, terminal]
  | cons b tail ih =>
    simp only [integrated, terminal, ih]
    abel

theorem closed_consistency (tag : Vertex → ZMod 2) (a : Vertex) (path : List Vertex)
    (closed : terminal a path = a) : integrated tag a path = 0 := by
  rw [integrated_eq, closed, sub_self]

theorem odd_receipt_excludes_one_tag (a : Vertex) (path : List Vertex)
    (closed : terminal a path = a) (v : ZMod 2) (odd : v ≠ 0) :
    ¬ ∃ tag : Vertex → ZMod 2, v = integrated tag a path := by
  rintro ⟨tag, h⟩
  exact odd (h.trans (closed_consistency tag a path closed))

/-- Likelihood of an ordered transcript when each fresh negative mark has probability p. -/
def likelihood (p : ℝ) : List Bool → ℝ
  | [] => 1
  | s :: word => (if s then p else 1-p) * likelihood p word

theorem all_cylinders_positive (p : ℝ) (hp : 0 < p) (hq : p < 1) (word : List Bool) :
    0 < likelihood p word := by
  induction word with
  | nil => norm_num [likelihood]
  | cons v vs ih =>
    cases v <;> simp only [likelihood, Bool.false_eq_true, if_false, if_true] <;>
      exact mul_pos (by linarith) ih

theorem finite_word_has_positive_overlap (word : List Bool) :
    0 < min (likelihood (1/3) word) (likelihood (1/2) word) := by
  apply lt_min <;> apply all_cylinders_positive <;> norm_num

theorem fresh_mark_calibration :
    ((1 - (1:ℝ)/3)/2 = 1/3) ∧ ((1 - (0:ℝ))/2 = 1/2) := by norm_num

theorem common_factor_lower {a b c d : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hc : 0 ≤ c) (hd : 0 ≤ d) :
    min a b * min c d ≤ min (a*c) (b*d) := by
  apply le_min
  · exact mul_le_mul (min_le_left ..) (min_le_left ..) (le_min hc hd) ha
  · exact mul_le_mul (min_le_right ..) (min_le_right ..) (le_min hc hd) hb

theorem binary_mark_common_probability :
    min (1/3:ℝ) (1/2) + min (2/3:ℝ) (1/2) = 5/6 := by norm_num

theorem ruler_rescaling (h k r : ℝ) (hk : k ≠ 0) :
    k * (r * (h/k)) = h*r := by field_simp

end MV.DistributedRecords

