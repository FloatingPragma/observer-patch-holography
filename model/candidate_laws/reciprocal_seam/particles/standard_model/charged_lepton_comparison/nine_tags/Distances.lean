import Mathlib.Tactic
import Mathlib.Analysis.InnerProductSpace.Basic

/-! Work polarisation and the size of a possible gap lattice.
The path realisation and its signed overlap counts are separate hypotheses. -/

namespace ReciprocalSeam.NineTags

open scoped InnerProductSpace

variable {V : Type*} [SeminormedAddCommGroup V]

/-- The common field F can include an arbitrary reference. -/
noncomputable def cost (F x y : V) : ℝ := ‖F + x + y‖ ^ 2 / 36

theorem cost_comm (F x y : V) : cost F x y = cost F y x := by
  unfold cost
  rw [add_assoc F x y, add_comm x y, ← add_assoc]

variable [InnerProductSpace ℝ V]

/-- Four readings on one common reference remove all constant and
single-position costs. -/
theorem contrast (F a b c d : V) :
    cost F a b + cost F c d - cost F a d - cost F c b =
      ⟪a - c, b - d⟫_ℝ / 18 := by
  simp only [cost, ← real_inner_self_eq_norm_sq, inner_add_left,
    inner_add_right, inner_sub_left, inner_sub_right, real_inner_comm]
  ring

/-- Three cuts of the same measured two-level comparison. -/
theorem gap_equalities (F v₀ v₁ v₂ v₃ v₄ : V) (A B : ℝ)
    (b01 : cost F v₀ v₁ = B) (b23 : cost F v₂ v₃ = B)
    (b04 : cost F v₀ v₄ = B) (b43 : cost F v₄ v₃ = B)
    (a02 : cost F v₀ v₂ = A) (a13 : cost F v₁ v₃ = A)
    (a03 : cost F v₀ v₃ = A) (a12 : cost F v₁ v₂ = A) :
    B - A = ⟪v₀ - v₃, v₁ - v₂⟫_ℝ / 36 ∧
    B - A = ⟪v₀ - v₂, v₁ - v₃⟫_ℝ / 36 ∧
    B - A = ⟪v₀ - v₃, v₄ - v₂⟫_ℝ / 18 := by
  have h₁ := contrast F v₀ v₁ v₃ v₂
  have h₂ := contrast F v₀ v₁ v₂ v₃
  have h₃ := contrast F v₀ v₄ v₃ v₂
  rw [b01, cost_comm F v₃ v₂, b23, a02, cost_comm F v₃ v₁, a13] at h₁
  rw [b01, b23, a03, cost_comm F v₂ v₁, a12] at h₂
  rw [b04, cost_comm F v₃ v₂, b23, a02, cost_comm F v₃ v₄, b43] at h₃
  exact ⟨by linarith only [h₁], by linarith only [h₂], by linarith only [h₃]⟩

/-- For paths measured in electric thirds the two inner products are
nine times their signed overlap counts. The first overlap is forced to
be twice the second. A bound on the first therefore bounds the gap. -/
theorem overlap_bound (gap u v : ℝ) (m d : ℤ) (links : ℕ)
    (h₁ : gap = u / 36) (h₃ : gap = v / 18)
    (first : u = 9 * (m : ℝ)) (last : v = 9 * (d : ℝ))
    (count : |m| ≤ (links : ℤ)) :
    gap = (d : ℝ) / 2 ∧ m = 2 * d ∧ 2 * |d| ≤ (links : ℤ) := by
  have twice : (m : ℝ) = 2 * (d : ℝ) := by linarith
  have twice' : m = 2 * d := by exact_mod_cast twice
  rw [twice', abs_mul] at count
  norm_num at count
  exact ⟨by linarith, twice', count⟩

/-- The deliberately widened interval lies strictly between 10/169 and
9/152. Their cross determinant is one. Two positive integer remainders
therefore reconstruct the numerator and denominator without a search. -/
theorem minimum_denominator (p q : ℤ) (hq : 0 < q)
    (lo : (591876 : ℝ) / 10000000 ≤ (p : ℝ) / (q : ℝ))
    (hi : (p : ℝ) / (q : ℝ) ≤ 591937 / 10000000) :
    19 ≤ p ∧ 302 ≤ q - p ∧ 321 ≤ q ∧ (q = 321 → p = 19) := by
  have pos : (0 : ℝ) < (q : ℝ) := by exact_mod_cast hq
  have below : 10 * (q : ℝ) < 169 * (p : ℝ) := by
    linarith only [pos, (le_div_iff₀ pos).mp lo]
  have above : 152 * (p : ℝ) < 9 * (q : ℝ) := by
    linarith only [pos, (div_le_iff₀ pos).mp hi]
  have low : 10 * q < 169 * p := by exact_mod_cast below
  have high : 152 * p < 9 * q := by exact_mod_cast above
  have u : 1 ≤ 169 * p - 10 * q := by omega
  have v : 1 ≤ 9 * q - 152 * p := by omega
  have hp : 19 ≤ p := by linarith only [u,v]
  have hr : 302 ≤ q - p := by linarith only [u,v]
  exact ⟨hp, hr, by omega, by omega⟩

/-- This is sharp for arithmetic alone. It makes no existence claim
about a circuit, a spectrum or an identified particle. -/
theorem arithmetic_witness :
    (591876 : ℝ) / 10000000 < 19 / 321 ∧
      (19 : ℝ) / 321 < 591937 / 10000000 := by
  norm_num

/-- If each adjacent gap separately comes from the overlap bound,
a common link budget must cover at least 604 links. The stronger 642
bound below requires a bound on the full span itself. -/
theorem adjacent_gaps (x y : ℝ) (p r : ℤ) (links : ℕ)
    (hx : x = (p : ℝ) / 2) (hy : y = (r : ℝ) / 2) (pos : 0 < x + y)
    (lo : (591876 : ℝ) / 10000000 ≤ x / (x + y))
    (hi : x / (x + y) ≤ 591937 / 10000000)
    (large : 2 * |r| ≤ (links : ℤ)) :
    19 ≤ p ∧ 302 ≤ r ∧ 321 ≤ p + r ∧ 604 ≤ links := by
  have span : x + y = ((p + r : ℤ) : ℝ) / 2 := by
    push_cast
    linarith
  have positive : (0 : ℝ) < ((p + r : ℤ) : ℝ) := by linarith
  have hq : 0 < p + r := by exact_mod_cast positive
  have frac : x / (x + y) = (p : ℝ) / ((p + r : ℤ) : ℝ) := by
    rw [span, hx, div_div_div_cancel_right₀ (by norm_num : (2 : ℝ) ≠ 0)]
  rw [frac] at lo hi
  obtain ⟨h₁,h₂,h₃,_⟩ := minimum_denominator p (p+r) hq lo hi
  have h₄ : r ≤ |r| := le_abs_self r
  exact ⟨h₁, by omega, h₃, by omega⟩

theorem span_links (q : ℤ) (links : ℕ)
    (den : 321 ≤ q) (whole : 2 * |q| ≤ (links : ℤ)) : 642 ≤ links := by
  have h : q ≤ |q| := le_abs_self q
  omega

/-- A tree whose paths have at most 188 links cannot realize this
interval when the full span is subject to the same overlap control. -/
theorem camera_exclusion (p q : ℤ) (links : ℕ) (hq : 0 < q)
    (whole : 2 * |q| ≤ (links : ℤ)) (measured : links ≤ 188) :
    ¬ ((591876 : ℝ) / 10000000 ≤ (p : ℝ) / (q : ℝ) ∧
       (p : ℝ) / (q : ℝ) ≤ 591937 / 10000000) := by
  rintro ⟨lo, hi⟩
  have lower := span_links q links (minimum_denominator p q hq lo hi).2.2.1 whole
  omega

end ReciprocalSeam.NineTags
