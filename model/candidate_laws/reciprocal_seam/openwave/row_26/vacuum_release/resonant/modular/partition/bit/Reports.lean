import Mathlib.Analysis.SpecialFunctions.Log.NegMulLog
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Fixed exterior probabilities and a parity-balanced active alphabet.
All masses are joint probabilities. Silent zero-mass labels are omitted. -/
namespace OPH.RimBit
open Real
noncomputable section

def term (m total : ℝ) := m * (log total - log m)

/-- Conditional entropy of one label versus the cost of its reference code. -/
theorem label_bound {m u x t : ℝ} (hm : 0 < m) (hu : 0 < u)
    (hx : 0 ≤ x) (ht : x ≤ t) :
    (m-x)*(log u-log m) + x - (t/u)*m ≤ term m u - term x t := by
  unfold term
  rcases hx.eq_or_lt with e|h
  · subst x
    have nn := mul_nonneg (div_nonneg ht hu.le) hm.le
    linarith
  have pt := lt_of_lt_of_le h ht
  have ht' := (div_pos pt hu)
  have k := log_le_sub_one_of_pos (div_pos (mul_pos ht' hm) h)
  rw [log_div (mul_pos ht' hm).ne' h.ne', log_mul ht'.ne' hm.ne',
    log_div pt.ne' hu.ne'] at k
  have r := mul_le_mul_of_nonneg_right k h.le
  rw [sub_mul, sub_mul, div_mul_cancel₀ _ h.ne'] at r
  linarith

/-- Each active label has total mass 2m and balanced reference parities. -/
theorem active_bound {m x y p : ℝ} (hm : 0 < m) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (h0 : x ≤ 1-p) (h1 : y ≤ p) (stable : x+y=2*m) :
    log (3/2) * (y-m) + (2-(1-p)/(3/5)-p/(2/5))*m ≤
    term m (3/5) + term m (2/5) - (term x (1-p) + term y p) := by
  have a := label_bound hm (by norm_num : (0:ℝ) < 3/5) hx h0
  have b := label_bound hm (by norm_num : (0:ℝ) < 2/5) hy h1
  rw [show (3:ℝ)/2 = (3/5)/(2/5) by norm_num, log_div (by norm_num : (3:ℝ)/5 ≠ 0) (by norm_num)]
  have eq : x = 2*m-y := by linarith
  rw [eq] at a ⊢
  linarith

/-- Conditional loss on any finite refinement. Positive even and odd
masses on frozen reports may be indexed separately, dropping zero bins. -/
theorem conditional_loss {A E O : Type*} [Fintype A] [Fintype E] [Fintype O]
    (m x y : A → ℝ) (u : E → ℝ) (v : O → ℝ) (p : ℝ)
    (even : ∑ i, u i = 3/5 - ∑ i, m i)
    (odd : ∑ i, v i = 2/5 - ∑ i, m i)
    (current : ∑ i, y i = p - ∑ i, v i)
    (hm : ∀ i, 0 < m i) (hu : ∀ i, 0 < u i) (hv : ∀ i, 0 < v i)
    (hx : ∀ i, 0 ≤ x i) (hy : ∀ i, 0 ≤ y i)
    (h0 : ∀ i, x i ≤ 1-p) (h1 : ∀ i, y i ≤ p)
    (h2 : ∀ i, u i ≤ 1-p) (h3 : ∀ i, v i ≤ p)
    (stable : ∀ i, x i + y i = 2*m i) :
    log (3/2)*(p-2/5) ≤
    (∑ i, (term (u i) (3/5) - term (u i) (1-p))) +
    (∑ i, (term (v i) (2/5) - term (v i) p)) +
    (∑ i, (term (m i) (3/5) + term (m i) (2/5) -
        (term (x i) (1-p) + term (y i) p))) := by
  have a := Finset.sum_le_sum (s := Finset.univ) fun i _ =>
    active_bound (hm i) (hx i) (hy i) (h0 i) (h1 i) (stable i)
  have b := Finset.sum_le_sum (s := Finset.univ) fun i _ =>
    label_bound (hu i) (by norm_num : (0:ℝ) < 3/5) (hu i).le (h2 i)
  have c := Finset.sum_le_sum (s := Finset.univ) fun i _ =>
    label_bound (hv i) (by norm_num : (0:ℝ) < 2/5) (hv i).le (h3 i)
  apply le_trans _ (add_le_add (add_le_add b c) a)
  simp only [sub_self, zero_mul, zero_add, Finset.sum_sub_distrib,
    Finset.sum_add_distrib, ← Finset.mul_sum, current, even, odd]
  exact le_of_eq (by ring)

/-- One responsive label. Opposite changes at equal starting masses
give no first-order change of joint entropy. -/
theorem stationary_pair {x y : ℝ → ℝ} {m s : ℝ} (hm : 0 < m)
    (hx : HasDerivAt x (-s) 0) (hy : HasDerivAt y s 0)
    (a : x 0 = m) (b : y 0 = m) :
    HasDerivAt (fun t => negMulLog (x t) + negMulLog (y t)) 0 0 := by
  have he := (hasDerivAt_negMulLog (x := x 0) (by rw [a]; exact hm.ne')).comp 0 hx
  have ho := (hasDerivAt_negMulLog (x := y 0) (by rw [b]; exact hm.ne')).comp 0 hy
  rw [a] at he
  rw [b] at ho
  convert he.fun_add ho using 1
  ring

/-- Even-active mass m has conditional probability m/(3/5), odd-active
mass m has conditional probability m/(2/5). Their cost contrast is fixed. -/
theorem contrast {m : ℝ} (hm : 0 < m) :
    -log (m/(3/5)) + log (m/(2/5)) = log (3/2) := by
  rw [log_div hm.ne' (by norm_num), log_div hm.ne' (by norm_num),
    show (3:ℝ)/2 = (3/5)/(2/5) by norm_num, log_div (by norm_num : (3:ℝ)/5 ≠ 0) (by norm_num)]
  ring

/-- The weak-field-null direction needs just one combination of
independently calibrated physical cost contrasts. -/
theorem held (x y c₁ c₄ β : ℝ) (weak : x+16*y=0) :
    β * (-(x+y)/2) + (c₁*x+c₄*y)/2 = y*(c₄-16*c₁+15*β)/2 := by
  rw [show x = -16*y by linarith]
  ring

assert_no_sorry conditional_loss
assert_no_sorry stationary_pair
assert_no_sorry contrast
assert_no_sorry held
end
end OPH.RimBit
