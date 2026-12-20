import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
The coarse word W is the delivered comparison at 105. Z records the
next hand at 110, with a single null outcome when it does not fire.
The winner is retained for counting completions and marginalized in
the measured law of (W,Z). The two support counts in extension.json
assume both signs possible where that hand fires. Each original
(winner, word) has reference mass 1/8.

The second calculation uses a fixed reference kernel r(Z|W). Its
calibration is a separate question. No geometric meaning of the
reference surprise follows from the identity.
-/

namespace Thread.Extended

noncomputable section

/-- At word 40 two winners each allow two signs. At word 12 one
winner allows only silence. Uniform mass per extended completion
cannot preserve even these two coarse reference masses. -/
theorem incompatible :
    ¬ ∃ a : ℝ, (2 * 2) * a = 2 / 8 ∧ (1 * 1) * a = 1 / 8 := by
  rintro ⟨a, h40, h12⟩
  linarith

/-- I indexes admissible pairs (W,Z), so impossible outcomes need
no zero reference weights. d counts the original winner choices. -/
def reference {I W : Type} (word : I → W) (d : W → ℝ) (r : I → ℝ) (i : I) :=
  d (word i) / 8 * r i

variable {I W : Type} [Fintype I]

def entropy (p : I → ℝ) := ∑ i, -(p i * Real.log (p i))
def mean (p f : I → ℝ) := ∑ i, p i * f i
def kl (p q : I → ℝ) := ∑ i, p i * Real.log (p i / q i)

/-- The identity allows zero observed mass on an admitted letter. -/
private theorem atom (x a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    -(x * Real.log x) + x * Real.log a - x * (-Real.log b) =
      x * Real.log 8 - x * Real.log (x / (a / 8 * b)) := by
  by_cases hx : x = 0
  · simp [hx]
  have h8 : (0 : ℝ) < 8 := by norm_num
  have h := div_pos ha h8
  rw [Real.log_div hx (mul_pos h hb).ne', Real.log_mul h.ne' hb.ne',
    Real.log_div ha.ne' h8.ne']
  ring

/-- Algebra for unit total mass. Probability assumptions enter the
bound below. The same conditional reference is used in both terms. -/
theorem modular (word : I → W) (d : W → ℝ) (r p : I → ℝ)
    (hd : ∀ i, 0 < d (word i)) (hr : ∀ i, 0 < r i) (hp : ∑ i, p i = 1) :
    entropy p + mean p (fun i => Real.log (d (word i))) -
      mean p (fun i => -Real.log (r i)) =
      Real.log 8 - kl p (reference word d r) := by
  unfold entropy mean kl reference
  rw [← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
  calc
    _ = ∑ i, (p i * Real.log 8 - p i * Real.log (p i / (d (word i) / 8 * r i))) :=
      Finset.sum_congr rfl fun i _ => atom _ _ _ (hd i) (hr i)
    _ = _ := by rw [Finset.sum_sub_distrib, ← Finset.sum_mul, hp, one_mul]

private theorem atomBound {x y : ℝ} (hx : 0 ≤ x) (hy : 0 < y) :
    x - y ≤ x * Real.log (x / y) := by
  rcases hx.eq_or_lt with h | h
  · subst x
    simp [hy.le]
  have hl := mul_le_mul_of_nonneg_left (Real.log_le_sub_one_of_pos (div_pos hy h)) hx
  rw [Real.log_div hy.ne' h.ne', mul_sub x (y / x), mul_div_cancel₀ _ h.ne'] at hl
  rw [Real.log_div h.ne' hy.ne']
  linarith

theorem nonnegative (p q : I → ℝ) (hp : ∑ i, p i = 1) (hq : ∑ i, q i = 1)
    (h : ∀ i, 0 ≤ p i) (k : ∀ i, 0 < q i) : 0 ≤ kl p q := by
  calc
    0 = ∑ i, (p i - q i) := by rw [Finset.sum_sub_distrib, hp, hq, sub_self]
    _ ≤ _ := Finset.sum_le_sum fun i _ => atomBound (h i) (k i)

/-- The normalized reference sets a sharp upper bound. -/
theorem ceiling (word : I → W) (d : W → ℝ) (r p : I → ℝ)
    (hd : ∀ i, 0 < d (word i)) (hr : ∀ i, 0 < r i)
    (hp : ∑ i, p i = 1) (h : ∀ i, 0 ≤ p i)
    (hq : ∑ i, reference word d r i = 1) :
    entropy p + mean p (fun i => Real.log (d (word i))) -
      mean p (fun i => -Real.log (r i)) ≤ Real.log 8 := by
  rw [modular word d r p hd hr hp]
  exact sub_le_self _ (nonnegative _ _ hp hq h fun i =>
    mul_pos (div_pos (hd i) (by norm_num)) (hr i))

theorem attained (word : I → W) (d : W → ℝ) (r : I → ℝ)
    (hd : ∀ i, 0 < d (word i)) (hr : ∀ i, 0 < r i)
    (hq : ∑ i, reference word d r i = 1) :
    let q := reference word d r
    entropy q + mean q (fun i => Real.log (d (word i))) -
      mean q (fun i => -Real.log (r i)) = Real.log 8 := by
  dsimp only
  rw [modular word d r _ hd hr hq, sub_eq_self]
  apply Finset.sum_eq_zero
  intro i _
  have k : 0 < reference word d r i := mul_pos (div_pos (hd i) (by norm_num)) (hr i)
  rw [div_self k.ne', Real.log_one, mul_zero]

assert_no_sorry incompatible
assert_no_sorry modular
assert_no_sorry nonnegative
assert_no_sorry ceiling
assert_no_sorry attained

end
end Thread.Extended
