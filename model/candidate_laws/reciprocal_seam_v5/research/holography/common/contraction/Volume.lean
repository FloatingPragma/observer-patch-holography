import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.Ring.Defs
import Mathlib.Util.AssertNoSorry

/-! Initial weight minus surviving weight. -/

namespace V5Common.Volume

variable {ι : Type*} [Fintype ι]

def left (K : ι → ι → ℝ) : ℕ → ι → ℝ
  | 0 => fun _ => 1
  | n+1 => fun i => ∑ j, K i j * left K n j

def volume (K : ι → ι → ℝ) (n : ℕ) : ℝ :=
  Fintype.card ι - ∑ i, left K n i

theorem nonneg (K : ι → ι → ℝ) (h : ∀ i j, 0 ≤ K i j) (n : ℕ) :
    ∀ i, 0 ≤ left K n i := by
  induction n with
  | zero => exact fun _ => zero_le_one
  | succ n ih =>
    intro i
    exact Finset.sum_nonneg fun j _ => mul_nonneg (h i j) (ih j)

theorem survive (K : ι → ι → ℝ) (h : ∀ i j, 0 ≤ K i j) (a : ι)
    (stay : 0 < K a a) (n : ℕ) : 0 < left K n a := by
  induction n with
  | zero => exact zero_lt_one
  | succ n ih =>
    rw [left]
    exact Finset.sum_pos' (fun j _ => mul_nonneg (h a j) (nonneg K h n j))
      ⟨a, Finset.mem_univ a, mul_pos stay ih⟩

theorem order (K L : ι → ι → ℝ) (h : ∀ i j, 0 ≤ K i j)
    (le : ∀ i j, K i j ≤ L i j) (n : ℕ) :
    ∀ i, left K n i ≤ left L n i := by
  induction n with
  | zero => exact fun _ => le_rfl
  | succ n ih =>
    intro i
    exact Finset.sum_le_sum fun j _ =>
      mul_le_mul (le i j) (ih j) (nonneg K h n j) ((h i j).trans (le i j))


theorem contraction (K L : ι → ι → ℝ) (h : ∀ i j, 0 ≤ K i j)
    (le : ∀ i j, K i j ≤ L i j) (a : ι) (stay : 0 < K a a)
    (strict : K a a < L a a) (n : ℕ) :
    volume L (n+1) < volume K (n+1) := by
  have hl : ∀ i j, 0 ≤ L i j := fun i j => (h i j).trans (le i j)
  have step : left K (n+1) a < left L (n+1) a := by
    rw [left, left]
    apply Finset.sum_lt_sum
    · exact fun j _ => mul_le_mul (le a j) (order K L h le n j)
        (nonneg K h n j) (hl a j)
    exact ⟨a, Finset.mem_univ a, lt_of_lt_of_le
      (mul_lt_mul_of_pos_right strict (survive K h a stay n))
      (mul_le_mul_of_nonneg_left (order K L h le n a) (hl a a))⟩
  unfold volume
  exact sub_lt_sub_left (Finset.sum_lt_sum (fun i _ => order K L h le (n+1) i)
    ⟨a, Finset.mem_univ a, step⟩) _

open Real

noncomputable def entropy (x : ℝ) : ℝ :=
  -x * log x + -(1-x) * log (1-x)

theorem tangent {x y : ℝ} (hx : 0 ≤ x) (hy : 0 < y) :
    -x * log x ≤ -x * log y + (y-x) := by
  rcases hx.eq_or_lt with h | h
  · rw [← h]
    simp [hy.le]
  have b := Real.log_le_sub_one_of_pos (div_pos hy h)
  rw [Real.log_div hy.ne' h.ne'] at b
  have c := mul_le_mul_of_nonneg_right b h.le
  rw [sub_mul, sub_mul, div_mul_cancel₀ _ h.ne'] at c
  linarith

/-- Finite entropy gain in the observed flag contracts the censored survey
at EVERY positive depth. The first premise is the natural reference bias.
The remaining matrix premises are checked on the transfer, prior to mixing. -/
theorem entropy_contracts (K L : ι → ι → ℝ) (q p : ℝ)
    (hq : 0 < q) (bias : q < 1-q) (hp : 0 ≤ p) (hp' : p ≤ 1)
    (gain : entropy q < entropy p)
    (h : ∀ i j, 0 ≤ K i j) (le : ∀ i j, K i j ≤ L i j)
    (a : ι) (stay : 0 < K a a) (strict : K a a < L a a) (n : ℕ) :
    (1-p)*volume K (n+1) + p*volume L (n+1) <
    (1-q)*volume K (n+1) + q*volume L (n+1) := by
  have qp : q < p := by
    by_contra! hrev
    have hc := mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr hrev)
      (sub_nonneg.mpr (Real.log_le_log hq bias.le))
    unfold entropy at gain
    linarith [tangent hp hq, tangent (sub_nonneg.mpr hp') (hq.trans bias)]
  have v := contraction K L h le a stay strict n
  linarith [mul_pos (sub_pos.mpr qp) (sub_pos.mpr v)]

assert_no_sorry entropy
assert_no_sorry tangent
assert_no_sorry entropy_contracts
assert_no_sorry nonneg
assert_no_sorry survive
assert_no_sorry order
assert_no_sorry contraction

end V5Common.Volume
