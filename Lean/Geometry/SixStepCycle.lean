import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Fintype.Card
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Six steps around a cycle need three coordinates

Promoted from the archive (`model/archived_laws/unison/proofs/openwave/echo/Six.lean`, namespace
`Proofs.Six`); the statements and proofs are the archived ones, with docstrings and the form
`six_points` for six points added.

WHAT IS READ.  Points of `ι → ℝ` for a finite set `ι` of coordinates, with the distance given by the
sum of the absolute coordinate differences (`length (q - p)`).

WHAT IS ASSUMED.  Six points `p 0, …, p 5` around a closed cycle: successive points (indices modulo
`6`) are at distance `1`, and points three steps apart are at distance `3`.

WHAT IS PROVED (Proposition "Six steps around a cycle" of the executable paper).
* `saturates`: on three steps of length one that span a distance of three, every coordinate moves in
  one direction.
* `opposite`: a coordinate used by one step is used only by the opposite step, with the reverse
  increment.
* `atLeastThree` (for the six steps) and `six_points` (for the six points): there are at least three
  coordinates.

In the paper the distances are numbers of contacts between homes, no measured lengths; the Lean
statement reads only the six points and their distances.
-/

namespace OPH.SixStepCycle

variable {ι : Type*} [Fintype ι]

/-- The sum of the absolute coordinates of a step. -/
def length (v : ι → ℝ) : ℝ := ∑ i, |v i|

/-- **No slack.**  If three steps of length one span a distance of three, every coordinate moves in
one direction along them. -/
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

/-- If the first of three numbers is positive and their sum has no slack, the other two are not
negative. -/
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

/-- If the first of three numbers is negative and their sum has no slack, the other two are not
positive. -/
private theorem negative {a b c : ℝ}
    (ha : a < 0) (h : |a + b + c| = |a| + |b| + |c|) :
    b ≤ 0 ∧ c ≤ 0 := by
  have h' : |-a + -b + -c| = |-a| + |-b| + |-c| := by
    simpa only [← neg_add, abs_neg] using h
  simpa only [neg_nonneg] using positive (neg_pos.mpr ha) h'

/-- A sum of three numbers with no slack keeps no slack when its terms are rotated. -/
private theorem rotate {a b c : ℝ}
    (h : |a + b + c| = |a| + |b| + |c|) :
    |c + a + b| = |c| + |a| + |b| := by
  rwa [add_assoc c, add_comm c, add_assoc |c|, add_comm |c|]

/-- **The opposite step.**  A coordinate used by one step is used only by the opposite step, with
exactly the reverse increment.  Four of the six triple equalities suffice. -/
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

/-- A step of length one moves at least one coordinate. -/
private theorem witness {v : ι → ℝ} (h : length v = 1) : ∃ i, v i ≠ 0 := by
  by_contra! hn
  simp [length, hn] at h

/-- **Six steps need three coordinates.**  Let `a` to `f` be the six successive steps of a closed
cycle (they add to zero), each of length one, with every three consecutive steps spanning a
distance of three.  Then there are at least three coordinates. -/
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

/-- **Six steps around a cycle, for six points.**  Six points `p 0, …, p 5` with successive points
(indices modulo `6`) at distance one and points three steps apart at distance three need at least
three coordinates. -/
theorem six_points (p : Fin 6 → ι → ℝ) (hstep : ∀ n : Fin 6, length (p (n + 1) - p n) = 1)
    (hopp : ∀ n : Fin 6, length (p (n + 3) - p n) = 3) : 3 ≤ Fintype.card ι := by
  have s0 : length (p 1 - p 0) = 1 := hstep 0
  have s1 : length (p 2 - p 1) = 1 := hstep 1
  have s2 : length (p 3 - p 2) = 1 := hstep 2
  have s3 : length (p 4 - p 3) = 1 := hstep 3
  have s4 : length (p 5 - p 4) = 1 := hstep 4
  have s5 : length (p 0 - p 5) = 1 := hstep 5
  have o0 : length (p 3 - p 0) = 3 := hopp 0
  have o1 : length (p 4 - p 1) = 3 := hopp 1
  have o2 : length (p 5 - p 2) = 3 := hopp 2
  have o3 : length (p 0 - p 3) = 3 := hopp 3
  have o4 : length (p 1 - p 4) = 3 := hopp 4
  have o5 : length (p 2 - p 5) = 3 := hopp 5
  refine atLeastThree (p 1 - p 0) (p 2 - p 1) (p 3 - p 2) (p 4 - p 3) (p 5 - p 4) (p 0 - p 5)
    (fun i => by simp only [Pi.sub_apply]; ring) s0 s1 s2 s3 s4 s5 ?_ ?_ ?_ ?_ ?_ ?_
  · rw [show p 1 - p 0 + (p 2 - p 1) + (p 3 - p 2) = p 3 - p 0 by abel]
    exact o0
  · rw [show p 2 - p 1 + (p 3 - p 2) + (p 4 - p 3) = p 4 - p 1 by abel]
    exact o1
  · rw [show p 3 - p 2 + (p 4 - p 3) + (p 5 - p 4) = p 5 - p 2 by abel]
    exact o2
  · rw [show p 4 - p 3 + (p 5 - p 4) + (p 0 - p 5) = p 0 - p 3 by abel]
    exact o3
  · rw [show p 5 - p 4 + (p 0 - p 5) + (p 1 - p 0) = p 1 - p 4 by abel]
    exact o4
  · rw [show p 0 - p 5 + (p 1 - p 0) + (p 2 - p 1) = p 2 - p 5 by abel]
    exact o5

end OPH.SixStepCycle

assert_no_sorry OPH.SixStepCycle.saturates
assert_no_sorry OPH.SixStepCycle.opposite
assert_no_sorry OPH.SixStepCycle.atLeastThree
assert_no_sorry OPH.SixStepCycle.six_points

#print axioms OPH.SixStepCycle.atLeastThree
#print axioms OPH.SixStepCycle.six_points
