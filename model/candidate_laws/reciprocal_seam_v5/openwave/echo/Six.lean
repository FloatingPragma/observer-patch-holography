import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Fintype.Card
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Six unit steps around a closed cycle, each consecutive triple of length
three. This bounds the number of real coordinates in an exact ℓ¹ chart. -/

namespace ReciprocalSeamV5.Six

variable {ι : Type*} [Fintype ι]

def length (v : ι → ℝ) : ℝ := ∑ i, |v i|

/-- Triangle equality on the observed triple leaves no coordinate slack. -/
theorem saturates {a b c : ι → ℝ}
    (ha : length a = 1) (hb : length b = 1) (hc : length c = 1)
    (h : length (a + b + c) = 3) (i : ι) :
    |a i + b i + c i| = |a i| + |b i| + |c i| := by
  let gap (j : ι) := |a j| + |b j| + |c j| - |a j + b j + c j|
  have hn : ∀ j ∈ Finset.univ, 0 ≤ gap j := by
    intro j _
    exact sub_nonneg.mpr ((abs_add_le _ _).trans
      (add_le_add (abs_add_le _ _) le_rfl))
  have hz : ∑ j, gap j = 0 := by
    simp only [gap, Finset.sum_sub_distrib, Finset.sum_add_distrib]
    change length a + length b + length c - length (a + b + c) = 0
    linarith
  exact (sub_eq_zero.mp ((Finset.sum_eq_zero_iff_of_nonneg hn).mp hz i
    (Finset.mem_univ i))).symm

private theorem positive {a b c : ℝ}
    (ha : 0 < a) (h : |a + b + c| = |a| + |b| + |c|) :
    0 ≤ b ∧ 0 ≤ c := by
  rw [abs_of_pos ha] at h
  rcases le_total 0 (a+b+c) with ht | ht
  · rw [abs_of_nonneg ht] at h
    constructor <;> linarith [le_abs_self b, le_abs_self c, neg_le_abs b, neg_le_abs c]
  · rw [abs_of_nonpos ht] at h
    exfalso
    linarith [neg_le_abs b, neg_le_abs c]

private theorem negative {a b c : ℝ}
    (ha : a < 0) (h : |a + b + c| = |a| + |b| + |c|) :
    b ≤ 0 ∧ c ≤ 0 := by
  have h' : |-a + -b + -c| = |-a| + |-b| + |-c| := by
    simpa only [← neg_add, abs_neg] using h
  simpa only [neg_nonneg] using positive (neg_pos.mpr ha) h'

private theorem rotate {a b c : ℝ}
    (h : |a + b + c| = |a| + |b| + |c|) :
    |c + a + b| = |c| + |a| + |b| := by
  rwa [add_assoc c, add_comm c, add_assoc |c|, add_comm |c|]

/-- A coordinate used by one edge is used only by its opposite, with
exactly the reverse increment. Four of the six triple equalities suffice. -/
theorem opposite {a b c d e f : ℝ} (h : a+b+c+d+e+f = 0) (ha : a ≠ 0)
    (abc : |a+b+c| = |a|+|b|+|c|) (bcd : |b+c+d| = |b|+|c|+|d|)
    (def' : |d+e+f| = |d|+|e|+|f|) (efa : |e+f+a| = |e|+|f|+|a|) :
    b = 0 ∧ c = 0 ∧ e = 0 ∧ f = 0 ∧ d = -a := by
  rcases lt_or_gt_of_ne ha with hn | hp
  · obtain ⟨hb,hc⟩ := negative hn abc
    obtain ⟨he,hf⟩ := negative hn (rotate efa)
    have hd : 0 < d := by linarith
    obtain ⟨hb',hc'⟩ := positive hd (rotate bcd)
    obtain ⟨he',hf'⟩ := positive hd def'
    exact ⟨le_antisymm hb hb', le_antisymm hc hc', le_antisymm he he',
      le_antisymm hf hf', by linarith⟩
  · obtain ⟨hb,hc⟩ := positive hp abc
    obtain ⟨he,hf⟩ := positive hp (rotate efa)
    have hd : d < 0 := by linarith
    obtain ⟨hb',hc'⟩ := negative hd (rotate bcd)
    obtain ⟨he',hf'⟩ := negative hd def'
    exact ⟨le_antisymm hb' hb, le_antisymm hc' hc, le_antisymm he' he,
      le_antisymm hf' hf, by linarith⟩

private theorem witness {v : ι → ℝ} (h : length v = 1) : ∃ i, v i ≠ 0 := by
  by_contra! hn
  simp [length, hn] at h

/-- In a representation by sums of absolute coordinate differences, take
a through f to be the six successive displacements. Closure telescopes.
Only the six edge lengths and the antipodal lengths enter. -/
theorem atLeastThree (a b c d e f : ι → ℝ)
    (h : ∀ i, a i + b i + c i + d i + e i + f i = 0)
    (ha : length a = 1) (hb : length b = 1) (hc : length c = 1)
    (hd : length d = 1) (he : length e = 1) (hf : length f = 1)
    (abc : length (a+b+c) = 3) (bcd : length (b+c+d) = 3)
    (cde : length (c+d+e) = 3) (def' : length (d+e+f) = 3)
    (efa : length (e+f+a) = 3) (fab : length (f+a+b) = 3) :
    3 ≤ Fintype.card ι := by
  classical
  obtain ⟨i,hi⟩ := witness ha
  obtain ⟨j,hj⟩ := witness hb
  obtain ⟨k,hk⟩ := witness hc
  have hi' := opposite (h i) hi (saturates ha hb hc abc i) (saturates hb hc hd bcd i)
    (saturates hd he hf def' i) (saturates he hf ha efa i)
  have hj' := opposite (show b j + c j + d j + e j + f j + a j = 0 by linarith [h j])
    hj (saturates hb hc hd bcd j) (saturates hc hd he cde j)
    (saturates he hf ha efa j) (saturates hf ha hb fab j)
  have ij : i ≠ j := fun eq => hj (eq ▸ hi'.1)
  have ik : i ≠ k := fun eq => hk (eq ▸ hi'.2.1)
  have jk : j ≠ k := fun eq => hk (eq ▸ hj'.1)
  simpa [ij, ik, jk] using Finset.card_le_univ ({i,j,k} : Finset ι)

assert_no_sorry saturates
assert_no_sorry opposite
assert_no_sorry atLeastThree

end ReciprocalSeamV5.Six
