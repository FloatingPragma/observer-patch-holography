import Mathlib.Data.Real.Basic
import Mathlib.Data.Finset.Max
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Return direction at every positive deadline

After a reflection, b n i is the signed difference of the two return
probabilities with exactly n marks strictly before the return, starting
at i in the selected half. The reflection, the first-step equations
and the factorization through a common prefix are external premises.
No sign is assumed for any b. Misses can have zero weight.
-/

namespace OPH.Duet.Port

structure System (ι : Type*) [Fintype ι] where
  K : ι → ι → ℝ
  u : ι → ℝ
  r : ι → ℝ
  b : ℕ → ι → ℝ
  edge : ∀ i j, 0 ≤ K i j
  row : ∀ i, ∑ j, K i j < 1
  mark : ∀ i, 0 < u i
  source : ∀ i, 0 ≤ r i
  first : ∀ i, b 0 i = r i + ∑ j, K i j * b 0 j
  next : ∀ n i, b (n+1) i = u i * b n i + ∑ j, K i j * b (n+1) j

variable {ι : Type*} [Fintype ι] (S : System ι)

/-- Even when arbitrarily many unmarked moves are possible, a negative
minimum contradicts the strict row bound. -/
theorem minimum (v : ι → ℝ) (h : ∀ i, ∑ j, S.K i j * v j ≤ v i)
    (i : ι) : 0 ≤ v i := by
  by_contra! neg
  obtain ⟨k, _, least⟩ := Finset.exists_min_image Finset.univ v ⟨i, Finset.mem_univ _⟩
  have hk := lt_of_le_of_lt (least i (Finset.mem_univ _)) neg
  have bad : v k < v k := calc
    v k < (∑ j, S.K k j) * v k := by
      simpa using mul_lt_mul_of_neg_right (S.row k) hk
    _ = ∑ j, S.K k j * v k := Finset.sum_mul _ _ _
    _ ≤ ∑ j, S.K k j * v j :=
      Finset.sum_le_sum fun j hj => mul_le_mul_of_nonneg_left (least j hj) (S.edge k j)
    _ ≤ v k := h k
  exact (lt_irrefl _ bad)

theorem nonnegative (n : ℕ) (i : ι) : 0 ≤ S.b n i := by
  induction n generalizing i with
  | zero =>
    apply minimum S (S.b 0) _ i
    intro j
    exact (le_add_of_nonneg_left (S.source j)).trans_eq (S.first j).symm
  | succ n ih =>
    apply minimum S (S.b (n+1)) _ i
    intro j
    exact (le_add_of_nonneg_left (mul_nonneg (S.mark j).le (ih j))).trans_eq
      (S.next n j).symm

/-- A directed path of positive unmarked coefficients from i to target. -/
inductive Path (target : ι) : ι → Prop where
  | here : Path target target
  | via {i j : ι} (positive : 0 < S.K i j) (tail : Path target j) : Path target i

variable {target i : ι}

theorem zero_marks (hit : 0 < S.r target) (path : Path S target i) :
    0 < S.b 0 i := by
  have each (k j : ι) := mul_nonneg (S.edge k j) (nonnegative S 0 j)
  induction path with
  | here =>
    rw [S.first]
    exact add_pos_of_pos_of_nonneg hit (Finset.sum_nonneg fun j _ => each target j)
  | @via k j positive _ ih =>
    rw [S.first]
    exact add_pos_of_nonneg_of_pos (S.source k)
      (Finset.sum_pos' (fun l _ => each k l) ⟨j, Finset.mem_univ _, mul_pos positive ih⟩)

theorem every_count (hit : 0 < S.r target) (path : Path S target i) (n : ℕ) :
    0 < S.b n i := by
  induction n with
  | zero => exact zero_marks S hit path
  | succ n ih =>
    rw [S.next]
    exact add_pos_of_pos_of_nonneg (mul_pos (S.mark i) ih)
      (Finset.sum_nonneg fun j _ => mul_nonneg (S.edge i j) (nonnegative S (n+1) j))

/-- P k is the common mass of reaching the selected departure after k
marks. It need not sum to one. A missed departure adds no contrast. -/
noncomputable def contrast (P : ℕ → ℝ) (start : ι) (n : ℕ) : ℝ :=
  ∑ k ∈ Finset.range (n+1), P k * S.b (n-k) start

variable {P : ℕ → ℝ}

theorem convolved (hit : 0 < S.r target) (path : Path S target i)
    (mass : ∀ k, 0 ≤ P k) (early : 0 < P 0) (n : ℕ) :
    0 < contrast S P i n :=
  Finset.sum_pos' (fun k _ => mul_nonneg (mass k) (nonnegative S _ i))
    ⟨0, Finset.mem_range.mpr (Nat.succ_pos n), mul_pos early (every_count S hit path _)⟩

theorem deadline (hit : 0 < S.r target) (path : Path S target i)
    (mass : ∀ k, 0 ≤ P k) (early : 0 < P 0) {d : ℕ} (hd : 0 < d) :
    0 < ∑ n ∈ Finset.range d, contrast S P i n :=
  Finset.sum_pos (fun n _ => convolved S hit path mass early n)
    ⟨0, Finset.mem_range.mpr hd⟩

assert_no_sorry minimum
assert_no_sorry nonnegative
assert_no_sorry zero_marks
assert_no_sorry every_count
assert_no_sorry convolved
assert_no_sorry deadline

end OPH.Duet.Port
