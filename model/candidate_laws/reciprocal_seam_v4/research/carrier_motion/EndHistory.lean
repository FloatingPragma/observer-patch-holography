import Mathlib.Data.Real.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Local probability histories and two moving tags. The row bounds are
certified separately by the integer sweep calculation in end_span.py. -/
namespace ReciprocalSeamV4.EndHistory

open scoped Matrix
open Finset

variable {n m : Type*} [Fintype n] [Fintype m]

omit [Fintype n] in
theorem row (A : Matrix n m ℝ) (x : m → ℝ) (r e : ℝ)
    (he : 0 ≤ e) (hx : ∀ j, |x j| ≤ e) (i : n)
    (hr : ∑ j, |A i j| ≤ r) : |(A *ᵥ x) i| ≤ r * e := by
  change |∑ j, A i j * x j| ≤ r * e
  calc
    _ ≤ ∑ j, |A i j * x j| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ j, |A i j| * e := by
      apply Finset.sum_le_sum
      intro j _
      rw [abs_mul]
      exact mul_le_mul_of_nonneg_left (hx j) (abs_nonneg _)
    _ ≤ r * e := by rw [← Finset.sum_mul]; exact mul_le_mul_of_nonneg_right hr he

/-- A left inverse to within a strict row contraction suffices, even
if the measured rates have absolute error e. Apply to differences. -/
theorem stable [DecidableEq n] [Nonempty n]
    (A : Matrix m n ℝ) (B : Matrix n m ℝ) (x : n → ℝ)
    (r q e : ℝ) (hq : q < 1) (he : 0 ≤ e)
    (hb : ∀ i, ∑ j, |B i j| ≤ r)
    (hc : ∀ i, ∑ j, |(1 - B * A : Matrix n n ℝ) i j| ≤ q)
    (hp : ∀ i, |(A *ᵥ x) i| ≤ e) :
    ∀ j, |x j| ≤ (r * e) / (1 - q) := by
  obtain ⟨k, _, h⟩ := Finset.exists_max_image univ (fun i => |x i|) univ_nonempty
  have hmax : ∀ j, |x j| ≤ |x k| := fun j => h j (mem_univ j)
  have h₁ := row B (A *ᵥ x) r e he hp k (hb k)
  have h₂ := row (1 - B * A : Matrix n n ℝ) x q |x k| (abs_nonneg _) hmax k (hc k)
  have ident : B *ᵥ (A *ᵥ x) + (1 - B * A : Matrix n n ℝ) *ᵥ x = x := by
    rw [Matrix.sub_mulVec, Matrix.one_mulVec, Matrix.mulVec_mulVec, add_comm, sub_add_cancel]
  have bound : |x k| ≤ r * e + q * |x k| := by
    calc
      _ = |(B *ᵥ (A *ᵥ x) + (1 - B * A : Matrix n n ℝ) *ᵥ x) k| := by rw [ident]
      _ ≤ _ := (abs_add_le _ _).trans (add_le_add h₁ h₂)
  intro j
  apply (hmax j).trans
  rw [le_div_iff₀ (sub_pos.mpr hq)]
  linarith

theorem distinguish [DecidableEq n] [Nonempty n]
    (A : Matrix m n ℝ) (B : Matrix n m ℝ) (x y : n → ℝ)
    (r q : ℝ) (hq : q < 1) (hb : ∀ i, ∑ j, |B i j| ≤ r)
    (hc : ∀ i, ∑ j, |(1 - B * A : Matrix n n ℝ) i j| ≤ q)
    (same : A *ᵥ x = A *ᵥ y) : x = y := by
  have hp : ∀ i, |(A *ᵥ (x-y)) i| ≤ 0 := by
    simp [Matrix.mulVec_sub, same]
  have h := stable A B (x-y) r q 0 hq le_rfl hb hc hp
  ext i
  have hi := h i
  simpa [sub_eq_zero] using hi

def upper (m : ℕ) : ℕ :=
  ((List.range (m+1)).map (fun l => 1+2*l+2*min 16 (1+2*l))).sum - 2

theorem questions : upper 11 = 398 ∧ 398 < 20^2 ∧
    3*13 + 9*(12*13/2) = 741 := by decide +kernel

/-- In frame coordinates, the two tag paths have equal squared
oriented volume. The last edge is the negative of the first. -/
def det (a b c d e f g h i : ℝ) : ℝ :=
  a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

theorem two_paths (a b c d e f g h i : ℝ) :
    det (-d-g) (-e-h) (-f-i) a b c d e f = -det a b c d e f g h i := by
  unfold det
  ring

theorem time_shift (a b r t d : ℝ) :
    (b*r+t) - (a*r+t) = d*r ↔ (b-a-d)*r = 0 := by
  constructor <;> intro h <;> linarith

assert_no_sorry row
assert_no_sorry stable
assert_no_sorry distinguish
assert_no_sorry questions
assert_no_sorry two_paths
assert_no_sorry time_shift
end ReciprocalSeamV4.EndHistory
