import Mathlib.Analysis.SpecialFunctions.BinaryEntropy
import Mathlib.Analysis.Convex.Jensen
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
M is the three-bit mask of the protected 105–107 preparation. Split
its eight values into four equal-input masks of total probability f
and four unequal-input masks of mass 1-f. Keep each group uniform.
The register retains the load word W and may append arbitrary finite
stochastic reports Z, with a fixed conditional law given M.

The contact table in seat_joint/Native.lean is input to this model.
At every unequal word the mask is determined. At each of words 0,40
only the final winner bit remains undetermined. Index the possible
(W,Z) given equal inputs by i. Its conditional mass and the posterior
probability of a left win are independent of f. Null reports count.
-/

namespace Thread.Mark
noncomputable section

variable {I J : Type*} [Fintype I] [Fintype J]

structure Reader (I : Type*) [Fintype I] where
  mass : I → ℝ
  post : I → ℝ
  nonneg : ∀ i, 0 ≤ mass i
  norm : ∑ i, mass i = 1
  valid : ∀ i, post i ∈ Set.Icc (0:ℝ) 1

def remaining (x : Reader I) := ∑ i, x.mass i * Real.binEntropy (x.post i)

/-- I(M, (W,Z)) = H(M) − H(M | W,Z). The four equiprobable masks
within each input group give two bits in addition to the group bit.
Only equal words contribute conditional mask uncertainty. -/
def info (x : Reader I) (f : ℝ) :=
  Real.binEntropy f + 2 * Real.log 2 -
    ∑ i, (f * x.mass i) * Real.binEntropy (x.post i)

/-- Explicit entropy of the eight masks minus their conditional
entropy given the observed register. -/
theorem expanded (x : Reader I) (f : ℝ) (lo : 0 < f) (hi : f < 1) :
    info x f = -f * Real.log (f/4) - (1-f) * Real.log ((1-f)/4) - f * remaining x := by
  have h4 : Real.log 4 = Real.log 2 + Real.log 2 := by
    rw [← Real.log_mul (by norm_num) (by norm_num)]
    norm_num
  simp only [info, remaining, Real.binEntropy, Real.log_inv, Finset.mul_sum, mul_assoc]
  rw [Real.log_div lo.ne' (by norm_num), Real.log_div (sub_pos.mpr hi).ne' (by norm_num), h4]
  ring

theorem slope (x : Reader I) : HasDerivAt (info x) (-remaining x) (1/2) := by
  have h : HasDerivAt Real.binEntropy 0 (1/2) := by
    simpa only [show (1 : ℝ) - 1/2 = 1/2 by norm_num, sub_self] using
      Real.hasDerivAt_binEntropy (p := 1/2) (by norm_num) (by norm_num)
  have eq : info x = fun f => Real.binEntropy f + 2 * Real.log 2 - f * remaining x := by
    funext f
    simp only [info, remaining, Finset.mul_sum, mul_assoc]
  rw [eq]
  simpa only [one_mul, zero_sub] using
    (h.add_const (2 * Real.log 2)).sub ((hasDerivAt_id' (𝕜 := ℝ) (1/2)).mul_const (remaining x))

theorem bounds (x : Reader I) :
    -Real.log 2 ≤ deriv (info x) (1/2) ∧ deriv (info x) (1/2) ≤ 0 := by
  rw [(slope x).deriv]
  constructor
  · apply neg_le_neg
    calc
      _ ≤ ∑ i, x.mass i * Real.log 2 :=
        Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left
          Real.binEntropy_le_log_two (x.nonneg i)
      _ = _ := by rw [← Finset.sum_mul, x.norm, one_mul]
  · exact neg_nonpos.mpr (Finset.sum_nonneg fun i _ => mul_nonneg (x.nonneg i)
      (Real.binEntropy_nonneg (x.valid i).1 (x.valid i).2))

/-- With W alone, the winner of each equal word remains fair. -/
theorem wordOnly (x : Reader I) (bare : ∀ i, x.post i = 1/2) :
    deriv (info x) (1/2) = -Real.log 2 := by
  rw [(slope x).deriv]
  simp only [remaining, bare, one_div, Real.binEntropy_two_inv, ← Finset.sum_mul, x.norm, one_mul]

/-- A larger register retains every inner answer. P gives the
distribution of refinements conditional on each inner answer.
Check both the masses and the posterior tower on the same ensemble. -/
theorem nested (x : Reader I) (y : Reader J) (P : I → J → ℝ)
    (hp : ∀ i j, 0 ≤ P i j) (hn : ∀ i, ∑ j, P i j = 1)
    (hm : ∀ j, y.mass j = ∑ i, x.mass i * P i j)
    (tower : ∀ i, x.post i = ∑ j, P i j * y.post j) :
    deriv (info x) (1/2) ≤ deriv (info y) (1/2) := by
  rw [(slope x).deriv, (slope y).deriv]
  apply neg_le_neg
  unfold remaining
  simp only [hm, Finset.sum_mul, mul_assoc]
  rw [Finset.sum_comm]
  apply Finset.sum_le_sum
  intro i _
  rw [← Finset.mul_sum, tower]
  apply mul_le_mul_of_nonneg_left _ (x.nonneg i)
  simpa only [smul_eq_mul] using Real.strictConcave_binEntropy.concaveOn.le_map_sum
    (p := y.post) (w := P i) (fun j _ => hp i j) (hn i) (fun j _ => y.valid j)

/-- Costs b,c predict the magnitudes of the negative slopes. Under
the same-sign doubled-radius hypothesis of Radii.lean, the errors
must pay at least the inner response, even for an enriched inner
register. The comparison is vacuous when that response is zero. -/
theorem budget (x : Reader I) (y : Reader J) (b c ε δ : ℝ)
    (order : deriv (info x) (1/2) ≤ deriv (info y) (1/2))
    (scale : 2*b ≤ c)
    (inner : |b + deriv (info x) (1/2)| ≤ ε)
    (outer : |c + deriv (info y) (1/2)| ≤ δ) :
    -deriv (info x) (1/2) ≤ 2*ε + δ := by
  linarith [(abs_le.mp inner).1, (abs_le.mp outer).2]

/-- The single-word inner baseline has full one-bit slope. -/
theorem wordBudget (y : Reader J) (b c ε δ : ℝ) (scale : 2*b ≤ c)
    (inner : |b - Real.log 2| ≤ ε)
    (outer : |c + deriv (info y) (1/2)| ≤ δ) :
    Real.log 2 ≤ 2*ε + δ := by
  linarith [(bounds y).1, (abs_le.mp inner).1, (abs_le.mp outer).2]

assert_no_sorry expanded
assert_no_sorry slope
assert_no_sorry bounds
assert_no_sorry wordOnly
assert_no_sorry nested
assert_no_sorry budget
assert_no_sorry wordBudget

end
end Thread.Mark
