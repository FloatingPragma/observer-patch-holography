import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.Order.BigOperators.GroupWithZero.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# A table of four product means: its local part and its exceptional part

**What is read.** Two observers each choose one of two settings and record a sign. `E j` is the
mean of the product of the two signs in the context `j`, with the contexts in the order
`00`, `01`, `10`, `11`. The score is `E 0 + E 1 + E 2 - E 3`.

**What is assumed.** Every mean lies between `-1` and `1`. The decomposition asks for a score
of at least two. The statements on shared signs start from a product model: the moment of a
set of signs is the product of one factor `ρ e` over the sources `e` that the set reads
(`moment`). That this factorization holds on the records of observers is a separate premise.

**What follows.** A table with score at least two is a mixture of the table that wins in all
four contexts, with the weight `(score - 2)/2`, and of four tables that fixed replies of the
two observers realize, with the weights `loss E i` (`local_realization`, `total_mass`,
`valid_weights`, `reconstruct`). Fixed replies score at most two (`local_score_bound`), every
table scores at most four (`algebraic_score_bound`), and a mixture with score `s` holds an
exceptional weight of at least `(s - 2)/2` (`exceptional_lower_bound`). On a finite roster
whose grants score at most `2 + 2 * changed i`, the sum of `changed` is at least half the excess
of the total score over two per grant (`changed_count_lower_bound`). In the product model the
four moments of three signs and of their product, divided by the three moments of the pairs,
give at most one (`triple_ratio_le_one`).
-/

set_option autoImplicit false

namespace EventAlgebra.ChshLocalDecomposition

noncomputable section

/-- The score of a table of four product means. -/
def score (E : Fin 4 → ℝ) : ℝ := E 0 + E 1 + E 2 - E 3
/-- The weight of the exceptional table: half the excess of the score over two. -/
def exceptional (E : Fin 4 → ℝ) : ℝ := (score E - 2) / 2
/-- The sign that wins in the context `j`: `-1` in the last context and `1` in the others. -/
def winSign (j : Fin 4) : ℝ := if j.val = 3 then -1 else 1
/-- The weight of the local table that loses in the context `j`. -/
def loss (E : Fin 4 → ℝ) (j : Fin 4) : ℝ := (1 - winSign j * E j) / 2
/-- The product mean in the context `j` of the local table that loses exactly in the context
`i`. -/
def localProduct (i j : Fin 4) : ℝ := if i.val = j.val then -winSign j else winSign j
/-- The sign of a reply: `-1` for `true` and `1` for `false`. -/
def binarySign (negative : Bool) : ℝ := if negative then -1 else 1

/-- Each table that loses in exactly one context is realized by fixed replies of the two
observers, one reply per setting. -/
theorem local_realization (i : Fin 4) : ∃ a0 a1 b0 b1 : Bool,
    localProduct i 0 = binarySign a0 * binarySign b0 ∧
    localProduct i 1 = binarySign a0 * binarySign b1 ∧
    localProduct i 2 = binarySign a1 * binarySign b0 ∧
    localProduct i 3 = binarySign a1 * binarySign b1 := by
  fin_cases i
  · exact ⟨false, true, true, false, by norm_num [binarySign, localProduct, winSign, Fin.coe_ofNat_eq_mod]⟩
  · exact ⟨false, false, false, true, by norm_num [binarySign, localProduct, winSign, Fin.coe_ofNat_eq_mod]⟩
  · exact ⟨false, true, false, false, by norm_num [binarySign, localProduct, winSign, Fin.coe_ofNat_eq_mod]⟩
  · exact ⟨false, false, false, false, by norm_num [binarySign, localProduct, winSign, Fin.coe_ofNat_eq_mod]⟩

/-- The exceptional weight and the four local weights sum to one. -/
theorem total_mass (E : Fin 4 → ℝ) : exceptional E + ∑ i, loss E i = 1 := by
  norm_num [exceptional, score, loss, winSign, Fin.sum_univ_four, Fin.coe_ofNat_eq_mod]
  ring

/-- For a score of at least two and means between `-1` and `1`, the exceptional weight lies
between zero and one and the four local weights are nonnegative. -/
theorem valid_weights (E : Fin 4 → ℝ) (hS : 2 ≤ score E)
    (hE : ∀ j, -1 ≤ E j ∧ E j ≤ 1) :
    0 ≤ exceptional E ∧ exceptional E ≤ 1 ∧ ∀ j, 0 ≤ loss E j := by
  have losses (j : Fin 4) : 0 ≤ loss E j := by
    obtain ⟨h1, h2⟩ := hE j
    unfold loss winSign
    split <;> linarith
  have mass := total_mass E
  have hsum : 0 ≤ ∑ i, loss E i := Finset.sum_nonneg fun i _ => losses i
  exact ⟨by unfold exceptional; linarith, by linarith, losses⟩

/-- In every context the mixture of the exceptional table and the four local tables returns
the mean `E j`. -/
theorem reconstruct (E : Fin 4 → ℝ) (j : Fin 4) :
    exceptional E * winSign j + ∑ i, loss E i * localProduct i j = E j := by
  have contexts : ∀ t : Fin 4, t = 0 ∨ t = 1 ∨ t = 2 ∨ t = 3 := by decide
  rcases contexts j with rfl | rfl | rfl | rfl <;>
    simp (config := { decide := true }) [exceptional, score, loss, localProduct,
      winSign, Fin.sum_univ_four, Fin.coe_ofNat_eq_mod] <;> ring

/-- Fixed replies of the two observers score at most two. -/
theorem local_score_bound (a0 a1 b0 b1 : Bool) :
    binarySign a0 * binarySign b0 + binarySign a0 * binarySign b1 +
    binarySign a1 * binarySign b0 - binarySign a1 * binarySign b1 ≤ 2 := by
  cases a0 <;> cases a1 <;> cases b0 <;> cases b1 <;> norm_num [binarySign]

/-- A table of four means between `-1` and `1` scores at most four. -/
theorem algebraic_score_bound (E : Fin 4 → ℝ) (h : ∀ j, -1 ≤ E j ∧ E j ≤ 1) :
    score E ≤ 4 := by
  unfold score
  linarith [(h 0).2, (h 1).2, (h 2).2, (h 3).1]

/-- A mixture with weight `q` on a part that scores at most four and weight `1 - q` on a part
that scores at most two, with total score `s`, has `(s - 2)/2 ≤ q`. -/
theorem exceptional_lower_bound (s q localScore exceptionalScore : ℝ)
    (hq : 0 ≤ q) (hp : q ≤ 1) (hl : localScore ≤ 2) (he : exceptionalScore ≤ 4)
    (hs : s = (1 - q) * localScore + q * exceptionalScore) : (s - 2) / 2 ≤ q := by
  have h1 := mul_le_mul_of_nonneg_left hl (sub_nonneg.mpr hp)
  have h2 := mul_le_mul_of_nonneg_left he hq
  linarith

/-- On a finite roster whose grant `i` scores at most `2 + 2 * changed i`, the sum of `changed`
is at least half the excess of the total score over two per grant. -/
theorem changed_count_lower_bound {ι : Type*} (s : Finset ι) (score changed : ι → ℝ)
    (limit : ∀ i ∈ s, score i ≤ 2 + 2 * changed i) :
    (∑ i ∈ s, score i - 2 * (s.card : ℝ)) / 2 ≤ ∑ i ∈ s, changed i := by
  have bound : ∑ i ∈ s, score i ≤ ∑ i ∈ s, (2 + 2 * changed i) := Finset.sum_le_sum limit
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_const, nsmul_eq_mul] at bound
  linarith

section SharedSigns

variable {ι : Type*}

/-- The factor of one source: `r` when the set of signs reads the source and `1` otherwise. -/
def factor (hit : Bool) (r : ℝ) : ℝ := if hit then r else 1
/-- The moment of a set of signs in the product model: the product of the factors `ρ e` over
the sources `e` with `hit e = true`. -/
def moment (sources : Finset ι) (ρ : ι → ℝ) (hit : ι → Bool) : ℝ :=
  ∏ e ∈ sources, factor (hit e) (ρ e)

/-- The identity of one source for the eight incidence patterns of three signs. -/
theorem one_source (a b c : Bool) (r : ℝ) :
    factor a r * factor b r * factor c r * factor ((a.xor b).xor c) r =
    factor (a.xor b) r * factor (a.xor c) r * factor (b.xor c) r *
    (if a && b && c then r ^ 4 else 1) := by
  cases a <;> cases b <;> cases c <;> norm_num [factor]
  ring

/-- The four moments of three signs and of their product equal the three moments of the pairs
times `ρ e ^ 4` over the sources that all three signs read. -/
theorem shared_source_identity (sources : Finset ι) (ρ : ι → ℝ) (a b c : ι → Bool) :
    moment sources ρ a * moment sources ρ b * moment sources ρ c *
      moment sources ρ (fun e => ((a e).xor (b e)).xor (c e)) =
    moment sources ρ (fun e => (a e).xor (b e)) *
      moment sources ρ (fun e => (a e).xor (c e)) *
      moment sources ρ (fun e => (b e).xor (c e)) *
      ∏ e ∈ sources, (if a e && b e && c e then (ρ e) ^ 4 else 1) := by
  simp only [moment, ← Finset.prod_mul_distrib]
  apply Finset.prod_congr rfl
  intro e _
  exact one_source (a e) (b e) (c e) (ρ e)

/-- With positive factors every moment is positive. -/
theorem moment_pos (sources : Finset ι) (ρ : ι → ℝ) (hit : ι → Bool)
    (hρ : ∀ e ∈ sources, 0 < ρ e) : 0 < moment sources ρ hit := by
  apply Finset.prod_pos
  intro e he
  cases hit e <;> simp [factor, hρ e he]

/-- With factors in `(0, 1]`, the four moments of three signs and of their product, divided by
the three moments of the pairs, give at most one. -/
theorem triple_ratio_le_one (sources : Finset ι) (ρ : ι → ℝ) (a b c : ι → Bool)
    (hr : ∀ e ∈ sources, 0 < ρ e ∧ ρ e ≤ 1) :
    (moment sources ρ a * moment sources ρ b * moment sources ρ c *
      moment sources ρ (fun e => ((a e).xor (b e)).xor (c e))) /
    (moment sources ρ (fun e => (a e).xor (b e)) *
      moment sources ρ (fun e => (a e).xor (c e)) *
      moment sources ρ (fun e => (b e).xor (c e))) ≤ 1 := by
  have positive (t : ι → Bool) := moment_pos sources ρ t fun e he => (hr e he).1
  have bound : (∏ e ∈ sources, (if a e && b e && c e then (ρ e) ^ 4 else 1)) ≤ 1 := by
    apply Finset.prod_le_one
    · intro e he
      split <;> positivity
    · intro e he
      split
      · exact pow_le_one₀ (hr e he).1.le (hr e he).2
      · exact le_rfl
  have den := mul_pos (mul_pos (positive fun e => (a e).xor (b e))
    (positive fun e => (a e).xor (c e))) (positive fun e => (b e).xor (c e))
  apply (div_le_iff₀ den).mpr
  rw [shared_source_identity, one_mul]
  exact mul_le_of_le_one_right den.le bound

end SharedSigns

end

#print axioms local_realization
#print axioms reconstruct
#print axioms valid_weights
#print axioms exceptional_lower_bound
#print axioms changed_count_lower_bound
#print axioms triple_ratio_le_one

end EventAlgebra.ChshLocalDecomposition
