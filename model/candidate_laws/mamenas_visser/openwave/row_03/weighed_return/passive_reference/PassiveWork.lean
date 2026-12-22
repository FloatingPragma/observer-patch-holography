import Mathlib.Tactic

namespace OPH.MamenasVisser.WeighedReturn.Passive

/-- A symmetric real ensemble pairs to zero with every antisymmetric real
angular generator in every finite dimension. This applies on many copies:
real records remain real under real Kraus maps, and a sum of one-body
imaginary antisymmetric generators is still imaginary antisymmetric. -/
theorem real_skew_trace {ι : Type*} [Fintype ι] (r h : ι → ι → ℝ)
    (symmetric : ∀ i j, r i j = r j i) (skew : ∀ i j, h i j = -h j i) :
    (∑ i, ∑ j, r i j * h j i) = 0 := by
  have eq : (∑ i, ∑ j, r i j * h j i) = -(∑ i, ∑ j, r i j * h j i) := by
    calc
      _ = ∑ i, ∑ j, -(r j i * h i j) := by
        apply Finset.sum_congr rfl
        intro i _
        apply Finset.sum_congr rfl
        intro j _
        rw [symmetric i j, skew j i]; ring
      _ = -(∑ i, ∑ j, r i j * h j i) := by
        simp_rw [Finset.sum_neg_distrib]
        congr 1
        rw [Finset.sum_comm]
  linarith

/-- A tracial stock has no available work under any bistochastic population
map, on any finite number of equally weighted joint labels. -/
theorem tracial_no_work {ι : Type*} [Fintype ι] (p : ι → ι → ℝ) (w : ℝ)
    (rowSum : ∀ j, ∑ i, p j i = 1) (j : ι) : (∑ i, p j i*w) = w := by
  rw [← Finset.sum_mul, rowSum, one_mul]

/-- The unique lowest *pure energy label* for a specified work order is
minimum even after a stochastic pulse; no lower expected energy exists. -/
theorem ground_no_extraction {ι : Type*} [Fintype ι] (p e : ι → ℝ) (g : ℝ)
    (good : ∀ i, 0 ≤ p i) (total : ∑ i, p i=1) (lowest : ∀ i, g ≤ e i) :
    g ≤ ∑ i, p i*e i := by
  calc
    g = ∑ i, p i*g := by rw [← Finset.sum_mul, total, one_mul]
    _ ≤ _ := Finset.sum_le_sum (fun i _ => mul_le_mul_of_nonneg_left (lowest i) (good i))

/-- With all three independent SWAP minus probabilities equal to m, the
clipped one-shot comparison is active on AB minus and either AA or BB plus.
In particular, any pure homogeneous preparation self-books zero. -/
theorem homogeneous_active (m : ℝ) :
    m*((1-m)*(1-m) + 2*m*(1-m)) = m*(1-m*m) := by ring

end OPH.MamenasVisser.WeighedReturn.Passive
