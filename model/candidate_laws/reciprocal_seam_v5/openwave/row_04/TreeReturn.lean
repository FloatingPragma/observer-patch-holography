import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Data.Fintype.Pigeonhole
import Mathlib.Data.Fintype.Pi
import Mathlib.Algebra.Order.Floor.Ring
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
One local return under a repeated finite unitary. The spectral measure of
the initial home has a reference line of weight w and d relative frequencies
in turns per list. A first-contact record splits it into orthogonal branches.
-/

open Real Finset
namespace ReciprocalSeamV5.TreeReturn
noncomputable section

def bin (x : ℝ) : Fin 10 :=
  ⟨⌊10 * Int.fract x⌋₊, by
    apply (Nat.floor_lt (mul_nonneg (by norm_num) (Int.fract_nonneg x))).mpr
    norm_num
    linarith [Int.fract_lt_one x]⟩

theorem close (x y : ℝ) (h : bin x = bin y) :
    809/1000 ≤ cos ((x - y) * (2 * π)) := by
  have e : ⌊10 * Int.fract x⌋₊ = ⌊10 * Int.fract y⌋₊ := congrArg Fin.val h
  have hx := Nat.floor_le (mul_nonneg (show (0:ℝ) ≤ 10 by norm_num) (Int.fract_nonneg x))
  have hy := Nat.floor_le (mul_nonneg (show (0:ℝ) ≤ 10 by norm_num) (Int.fract_nonneg y))
  have hx' := Nat.lt_floor_add_one (10 * Int.fract x)
  have hy' := Nat.lt_floor_add_one (10 * Int.fract y)
  rw [e] at hx hx'
  have hd : |Int.fract x - Int.fract y| ≤ 1/10 := abs_le.mpr ⟨by linarith, by linarith⟩
  have bound : |(Int.fract x - Int.fract y) * (2 * π)| ≤ π / 5 := by
    rw [abs_mul, abs_of_pos (show 0 < 2 * π by linarith [pi_pos])]
    linarith [mul_le_mul_of_nonneg_right hd pi_pos.le]
  have sq : (2236:ℝ)/1000 ≤ √5 := by
    nlinarith [sq_sqrt (by norm_num : (0:ℝ) ≤ 5), sqrt_nonneg (5:ℝ)]
  rw [← Real.cos_sub_int_mul_two_pi ((x - y) * (2 * π)) (⌊x⌋ - ⌊y⌋)]
  rw [Int.cast_sub, ← Int.self_sub_fract, ← Int.self_sub_fract]
  rw [show (x - y) * (2 * π) - (x - Int.fract x - (y - Int.fract y)) * (2 * π) =
    (Int.fract x - Int.fract y) * (2 * π) by ring]
  have hcos := cos_le_cos_of_nonneg_of_le_pi (abs_nonneg _) (by linarith [pi_pos]) bound
  rw [cos_abs, cos_pi_div_five] at hcos
  linarith

theorem simultaneous {d : ℕ} (t : Fin d → ℝ) (k : ℕ) :
    ∃ n : ℕ, k ≤ n ∧ n ≤ 10^d * k ∧
      ∀ i, 809/1000 ≤ cos ((n : ℝ) * t i * (2 * π)) := by
  let f (r : Fin (10^d + 1)) (i : Fin d) := bin ((r.val:ℝ) * k * t i)
  obtain ⟨a,b,ne,eq⟩ := Fintype.exists_ne_map_eq_of_card_lt f (by
    rw [Fintype.card_fun, Fintype.card_fin, Fintype.card_fin, Fintype.card_fin]
    exact Nat.lt_succ_self _)
  have step : ∀ r s : Fin (10^d+1), s < r → f r = f s →
      ∃ n : ℕ, k ≤ n ∧ n ≤ 10^d * k ∧
        ∀ i, 809/1000 ≤ cos ((n : ℝ) * t i * (2 * π)) := by
    intro r s lt h
    have hrs : s.val < r.val := lt
    refine ⟨(r.val-s.val)*k, Nat.le_mul_of_pos_left _ (Nat.sub_pos_of_lt hrs),
      Nat.mul_le_mul_right _ ((Nat.sub_le _ _).trans (Nat.le_of_lt_succ r.isLt)), ?_⟩
    intro i
    rw [Nat.cast_mul, Nat.cast_sub hrs.le, sub_mul, sub_mul]
    exact close _ _ (congrFun h i)
  rcases lt_or_gt_of_ne ne with h|h
  · exact step b a h eq.symm
  · exact step a b h eq

/-- Both branches of the split are orthogonal, so the probabilities for a
rank-one detector on the two normalized branches sum to at most one. -/
theorem copied (p x y : ℝ) (hp : |p-1/2| ≤ 1/1000)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hxy : x+y ≤ 1) :
    p*x+(1-p)*y ≤ 501/1000 := by
  obtain ⟨l,r⟩ := abs_le.mp hp
  have u := mul_le_mul_of_nonneg_right r hx
  have v := mul_le_mul_of_nonneg_right l hy
  linarith

theorem visible {d : ℕ} (t a : Fin d → ℝ) (w : ℝ) (hw : 0 ≤ w)
    (ha : ∀ i, 0 ≤ a i) (hs : w + ∑ i, a i = 1)
    (free interrupted : ℕ → ℝ)
    (hf : ∀ n : ℕ, (w + ∑ i, a i * cos ((n:ℝ) * t i * (2 * π)))^2 ≤ free n)
    (hb : ∀ n, 0 < n → interrupted n ≤ 501/1000)
    (k : ℕ) (hk : 0 < k) :
    ∃ n, k ≤ n ∧ n ≤ 10^d * k ∧ 153/1000 < free n - interrupted n := by
  obtain ⟨n,lo,hi,h⟩ := simultaneous t k
  refine ⟨n,lo,hi,?_⟩
  have hb' := hb n (hk.trans_le lo)
  have q := Finset.sum_le_sum (s := univ)
    (fun i _ => mul_le_mul_of_nonneg_left (h i) (ha i))
  rw [← Finset.sum_mul] at q
  have u : 809/1000 ≤ w + ∑ i, a i * cos ((n:ℝ) * t i * (2 * π)) := by linarith
  have u2 := mul_self_le_mul_self (by norm_num : (0 : ℝ) ≤ 809/1000) u
  nlinarith only [hf n, hb', u2]

assert_no_sorry close
assert_no_sorry simultaneous
assert_no_sorry copied
assert_no_sorry visible
end
end ReciprocalSeamV5.TreeReturn
