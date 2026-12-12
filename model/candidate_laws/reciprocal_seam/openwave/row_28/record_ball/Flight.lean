import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Scalar identities for the observed branches of a partial exchange.
Here w is a squared analyser overlap, D is the modulus of the determinant
of that branch, and p is its probability for the actual input. They are
distinct quantities. The comparison N = 2√det ρ is made at each end.
The conversion of the rapidity and N to light flight and physical lapse
is not assumed by the algebra.
-/
namespace ReciprocalSeam.RecordBall.Flight
set_option autoImplicit false

theorem exchange (h : ℝ) : Real.cos (h/2)^2 + Real.sin (h/2)^2 = 1 := by
  linarith [Real.sin_sq_add_cos_sq (h/2)]

/-- In the basis with fresh input |0⟩ the triangular branch has
diagonal entries (c+i t)a and c a, off-diagonal i t b, with
|a|² = w and |b|² = 1-w. The two reported scalars are |det K|
and tr(K K†). -/
theorem branch {c t w D T : ℝ} (circle : c^2+t^2 = 1)
    (hc : 0 < c) (hw : 0 ≤ w) (hd : 0 ≤ D)
    (det : D^2 = ((c^2+t^2)*w)*(c^2*w))
    (tr : T = (c^2+t^2)*w + t^2*(1-w) + c^2*w) :
    D = c*w ∧ T = 2*c^2*w + t^2 := by
  rw [circle] at det
  have sq : D^2 = (c*w)^2 := by linarith
  constructor
  · rcases sq_eq_sq_iff_eq_or_eq_neg.mp sq with same | neg
    · exact same
    · linarith [mul_nonneg hc.le hw]
  · linarith

/-- In a balanced branch the product of the endpoint comparison
and the observed probability is c/2 times the input comparison.
The determinant hypothesis comes from p ρ₁ = K ρ₀ K†. -/
theorem transfer {N₀ N₁ c p : ℝ} (start : 0 < N₀) (finish : 0 < N₁)
    (hc : 0 < c) (weight : 0 ≤ p)
    (det : p^2*(N₁^2/4) = (c/2)^2*(N₀^2/4)) :
    p = (c/2)*N₀/N₁ := by
  have h : (p*N₁)^2 = (c/2*N₀)^2 := by linarith
  apply (eq_div_iff finish.ne').mpr
  rcases sq_eq_sq_iff_eq_or_eq_neg.mp h with same | neg
  · exact same
  · linarith [mul_nonneg weight finish.le, mul_pos (half_pos hc) start]

/-- Products remove every intermediate comparison. Each step can
have a different c. p i is conditional on the preceding record. -/
theorem path (N c p : ℕ → ℝ) (n : ℕ)
    (pos : ∀ i ≤ n, 0 < N i)
    (step : ∀ i < n, p i = (c i/2)*N i/N (i+1)) :
    (∏ i ∈ Finset.range n, p i) =
      (∏ i ∈ Finset.range n, (c i/2)) * N 0 / N n := by
  induction n with
  | zero => simp [(pos 0 le_rfl).ne']
  | succ n ih =>
    have i := ih (fun k hk => pos k (Nat.le_succ_of_le hk))
      (fun k hk => step k (Nat.lt_succ_of_lt hk))
    rw [Finset.prod_range_succ, Finset.prod_range_succ, i, step n (Nat.lt_succ_self _)]
    have h := pos n (Nat.le_succ _)
    have j := pos (n+1) le_rfl
    field_simp

/-- The reverse must have the same determinant product and the
two exchanged endpoint comparisons. Reversing settings alone is not
a proof that the endpoint records match. -/
theorem reciprocal {N₀ N₁ D p r : ℝ}
    (start : 0 < N₀) (finish : 0 < N₁) (hd : 0 < D)
    (forward : p = D*N₀/N₁) (back : r = D*N₁/N₀) :
    p*r = D^2 ∧ p/r = (N₀/N₁)^2 := by
  rw [forward, back]
  constructor <;> field_simp

/-- The centre displacement formula uses the trace to determinant
ratio. For an unbalanced analyser w is not the branch probability. -/
noncomputable def front (c t w : ℝ) : ℝ := c + t^2/(2*c*w)

theorem centre {c t w D T : ℝ} (hc : 0 < c) (hw : 0 < w)
    (det : D = c*w) (tr : T = 2*c^2*w + t^2) :
    T/(2*D) = front c t w := by
  unfold front
  rw [det, tr]
  field_simp

theorem balanced {c t : ℝ} (hc : 0 < c) (circle : c^2+t^2 = 1) :
    front c t (1/2) = 1/c := by
  unfold front
  field_simp
  linarith

theorem larger {c t w : ℝ} (hc : 0 < c) (circle : c^2+t^2 = 1)
    (heavy : 1/2 ≤ w) : front c t w ≤ 1/c := by
  rw [← balanced hc circle]
  unfold front
  apply add_le_add_right
  exact div_le_div_of_nonneg_left (sq_nonneg _)
    (mul_pos (mul_pos two_pos hc) (by norm_num))
    (mul_le_mul_of_nonneg_left heavy (mul_pos two_pos hc).le)

/-- Both outcomes must have positive overlap for both fronts to be
defined. The smaller displacement cannot beat the balanced guarantee. -/
theorem maximin {c t w : ℝ} (hc : 0 < c) (circle : c^2+t^2 = 1)
    (_lo : 0 < w) (_hi : w < 1) :
    min (front c t w) (front c t (1-w)) ≤ front c t (1/2) := by
  rw [balanced hc circle]
  rcases le_total (1/2 : ℝ) w with left | right
  · exact (min_le_left _ _).trans (larger hc circle left)
  · exact (min_le_right _ _).trans (larger hc circle (by linarith))

/-- Finite rank-one measurements. Effect weights sum to two, and
their weighted squared overlaps sum to one. At least one full-rank
branch therefore moves no farther than the balanced step. -/
theorem finiteAnalyser {ι : Type*} (s : Finset ι) (w p : ι → ℝ)
    (positive : ∀ i ∈ s, 0 < w i) (weight : ∑ i ∈ s, w i = 2)
    (complete : ∑ i ∈ s, w i * p i = 1)
    {c t : ℝ} (hc : 0 < c) (circle : c^2+t^2 = 1) :
    ∃ i ∈ s, 1/2 ≤ p i ∧ front c t (p i) ≤ 1/c := by
  have ne : s.Nonempty := by
    by_contra! empty
    simp [empty] at weight
  have witness : ∃ i ∈ s, 1/2 ≤ p i := by
    by_contra! small
    have lt : ∑ i ∈ s, w i * p i < ∑ i ∈ s, w i * (1/2) :=
      Finset.sum_lt_sum_of_nonempty ne fun i hi => mul_lt_mul_of_pos_left (small i hi) (positive i hi)
    rw [← Finset.sum_mul, weight, complete] at lt
    norm_num at lt
  obtain ⟨i, hi, big⟩ := witness
  exact ⟨i, hi, big, larger hc circle big⟩

/-- Attaining the guarantee with a nonzero swap requires every overlap
to be balanced. Singular branches are allowed in the hypothesis. -/
theorem onlyBalanced {ι : Type*} (s : Finset ι) (w p : ι → ℝ)
    (positive : ∀ i ∈ s, 0 < w i) (weight : ∑ i ∈ s, w i = 2)
    (complete : ∑ i ∈ s, w i * p i = 1)
    {c t : ℝ} (hc : 0 < c) (ht : t ≠ 0) (circle : c^2+t^2 = 1)
    (best : ∀ i ∈ s, 0 < p i → 1/c ≤ front c t (p i)) :
    ∀ i ∈ s, p i = 1/2 := by
  have le (i) (hi : i ∈ s) : p i ≤ 1/2 := by
    by_contra! big
    have rev := best i hi (by linarith)
    rw [← balanced hc circle] at rev
    unfold front at rev
    have lt := div_lt_div_of_pos_left (sq_pos_of_ne_zero ht)
      (show 0 < 2*c*(1/2) by linarith) (mul_lt_mul_of_pos_left big (mul_pos two_pos hc))
    linarith
  intro j hj
  apply le_antisymm (le j hj)
  by_contra! small
  have lt : ∑ i ∈ s, w i * p i < ∑ i ∈ s, w i * (1/2) :=
    Finset.sum_lt_sum (fun i hi => mul_le_mul_of_nonneg_left (le i hi) (positive i hi).le)
      ⟨j, hj, mul_lt_mul_of_pos_left small (positive j hj)⟩
  rw [← Finset.sum_mul, weight, complete] at lt
  norm_num at lt

/-- For a fixed start, D are the positive determinant weights of the
invertible branches and Y their new hyperbolic cosines. This selects
one possible next outcome for the repeated worst-outcome bound. -/
theorem branchBound {ι : Type*} (s : Finset ι) (D Y : ι → ℝ)
    {X c : ℝ} (hc : 0 < c) (weights : ∑ i ∈ s, D i = c)
    (positive : ∀ i ∈ s, 0 < D i) (bound : ∑ i ∈ s, D i * Y i ≤ X) :
    ∃ i ∈ s, Y i ≤ X/c := by
  have ne : s.Nonempty := by
    by_contra! empty
    simp [empty] at weights
    linarith
  by_contra! big
  have lt : ∑ i ∈ s, D i * (X/c) < ∑ i ∈ s, D i * Y i :=
    Finset.sum_lt_sum_of_nonempty ne fun i hi => mul_lt_mul_of_pos_left (big i hi) (positive i hi)
  rw [← Finset.sum_mul, weights, mul_div_cancel₀ _ hc.ne'] at lt
  exact (not_lt_of_ge bound) lt

assert_no_sorry finiteAnalyser
assert_no_sorry onlyBalanced
assert_no_sorry branchBound
assert_no_sorry exchange
assert_no_sorry branch
assert_no_sorry transfer
assert_no_sorry path
assert_no_sorry reciprocal
assert_no_sorry centre
assert_no_sorry balanced
assert_no_sorry larger
assert_no_sorry maximin
end ReciprocalSeam.RecordBall.Flight
