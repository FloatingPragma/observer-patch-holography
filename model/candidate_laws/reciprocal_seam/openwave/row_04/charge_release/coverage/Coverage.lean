import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Scalar consequences of the measured witness and the separate operator bounds. -/
namespace ReciprocalSeam.OW04.Coverage

/-- The denominator is positive. The least certified fraction uses the
smallest allowed witness and the largest allowed trace. -/
theorem fraction {W L H F : ℝ}
    (witness : 13654 / 1000000 < W)
    (trace : L ≤ 19096 / 1000000) (positive : 0 < L)
    (signal : W + L ≤ H) (normalized : H / (2 * L) ≤ F) :
    8575 / 10000 < F := by
  apply lt_of_lt_of_le _ normalized
  apply (lt_div_iff₀ (by linarith : 0 < 2 * L)).2
  linarith

/-- A witness cap per unit probability bounds the probability from below.
The positive witness already forces positivity of p. -/
theorem probability {W p : ℝ}
    (witness : 13654 / 1000000 < W)
    (_nonnegative : 0 ≤ p) (cap : W ≤ (857 / 10000) * p) :
    1593 / 10000 < p := by
  linarith

/-- After expansion the mixed fourth-order terms cancel. Each remaining
term has a nonnegative coefficient times one of the two slacks. -/
theorem product {g h M k l : ℝ}
    (g0 : 0 ≤ g) (h0 : 0 ≤ h) (gM : g ≤ M) (hM : h ≤ M)
    (k0 : 0 ≤ k) (l0 : 0 ≤ l) :
    g * h * (k + 1) * (l + 1) ≤ (M + h * l) * (M + g * k) := by
  have s := sub_nonneg.mpr gM
  have t := sub_nonneg.mpr hM
  linarith only [mul_nonneg (g0.trans gM) s, mul_nonneg g0 t,
    mul_nonneg (mul_nonneg g0 k0) t, mul_nonneg (mul_nonneg h0 l0) s]

/-- With the separate bounds on the first contribution and the remainder,
the measured trace controls both probabilities and the normalized signal.
The witness itself forces strict positivity of the first contribution. -/
theorem coverage {W L s₁ s₂ t₁ p q : ℝ}
    (witness : 13654 / 1000000 < W) (trace : L ≤ 19096 / 1000000)
    (_first : 0 ≤ s₁) (rest : 0 ≤ s₂) (total : s₁ + s₂ ≤ L)
    (split : W ≤ (9072 / 10000) * t₁ - s₁ + (4261184 / 10000000) * s₂)
    (upper : t₁ ≤ 2 * s₁) (weight : s₁ / (8569 / 100000) ≤ p)
    (cap : W ≤ (604 / 10000) * q) :
    1658 / 10000 < p ∧ 2260 / 10000 < q ∧ 0 < s₁ ∧
    9452 / 10000 < t₁ / (2 * s₁) := by
  have lower : 142083 / 10000000 < s₁ := by
    linarith only [witness, trace, total, split, upper]
  have positive : 0 < s₁ := by linarith only [lower]
  refine ⟨?_, ?_, positive, ?_⟩
  · linarith only [lower, weight]
  · linarith only [witness, cap]
  · apply (lt_div_iff₀ (by linarith only [positive] : 0 < 2 * s₁)).2
    linarith only [witness, trace, rest, total, split]

/-- The two factors in the denominator dominate a+b and n*b, respectively.
The comparison holds for real n, hence also for integral counts. -/
theorem schur {n a b A : ℝ}
    (count : 2 ≤ n) (order : b ≤ a) (positive : 0 < b)
    (remaining : b * (n - 1) ≤ A) :
    n * a * b / ((A + a) * (A + b)) ≤ a / (a + b) := by
  have ha := positive.trans_le order
  have hA : b ≤ A := by
    linarith only [remaining, mul_nonneg positive.le (sub_nonneg.mpr count)]
  have hab : 0 < a + b := add_pos ha positive
  have left : a + b ≤ A + a := by linarith only [hA]
  have right : n * b ≤ A + b := by linarith only [remaining]
  have hn : 0 < n * b := mul_pos (by linarith only [count]) positive
  apply (div_le_div_iff₀ (mul_pos (hab.trans_le left) (hn.trans_le right)) hab).2
  have bound := mul_le_mul left right hn.le (hab.trans_le left).le
  linarith only [mul_le_mul_of_nonneg_left bound ha.le]

assert_no_sorry coverage
assert_no_sorry schur
assert_no_sorry fraction
assert_no_sorry probability
assert_no_sorry product
end ReciprocalSeam.OW04.Coverage
