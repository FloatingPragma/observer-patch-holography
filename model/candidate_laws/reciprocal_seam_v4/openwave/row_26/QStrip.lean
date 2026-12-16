import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two receiving faces Q and B joined through M. The non-null factors and
the two stress balances are finite gate hypotheses. The scalar geometry,
kinetic ratio and optical determinant ratio must be supplied independently.
No continuous conservation law is inferred from point samples here. -/

namespace ReciprocalSeam.QStrip

theorem strip {q m b u v : ℝ} (hu : u ≠ 0) (hv : v ≠ 0)
    (left : u * (q - m) = 0) (right : v * (m - b) = 0) :
    q = m ∧ m = b :=
  ⟨sub_eq_zero.mp ((mul_eq_zero.mp left).resolve_left hu),
   sub_eq_zero.mp ((mul_eq_zero.mp right).resolve_left hv)⟩

variable {ι : Type*}

/-- D is the positive square root of the optical determinant. The common
normalization may change from word to word. Neither area is a ratio input. -/
theorem areaRatio {k d : ℝ} (hk : 0 < k) (hd : 0 < d)
    (A B K L D E Z M W u v : ι → ℝ)
    (hu : ∀ i, u i ≠ 0) (hv : ∀ i, v i ≠ 0) (hw : ∀ i, W i ≠ 0)
    (left : ∀ i, u i * (Z i - M i) = 0) (right : ∀ i, v i * (M i - W i) = 0)
    (qGeom : ∀ i, A i * Z i ^ 2 = K i ^ 2 * D i)
    (bGeom : ∀ i, B i * W i ^ 2 = L i ^ 2 * E i)
    (kinetic : ∀ i, K i = k * L i) (optical : ∀ i, D i = d * E i) :
    0 < k ^ 2 * d ∧ ∀ i, A i = (k ^ 2 * d) * B i := by
  refine ⟨mul_pos (pow_pos hk 2) hd, ?_⟩
  intro i
  obtain ⟨h₁, h₂⟩ := strip (hu i) (hv i) (left i) (right i)
  apply mul_right_cancel₀ (pow_ne_zero 2 (hw i))
  calc
    A i * W i ^ 2 = (k * L i) ^ 2 * (d * E i) := by
      rw [← h₂, ← h₁, qGeom, kinetic, optical]
    _ = (k ^ 2 * d) * (B i * W i ^ 2) := by rw [bGeom]; ring
    _ = _ := by ring

variable [Fintype ι]

/-- Two distributions on the same words, each used at both receivers.
The identity even allows signed weights, e.g. a slope of the distribution. -/
theorem meanChange (A B w v : ι → ℝ) {R : ℝ} (ratio : ∀ i, A i = R * B i) :
    (∑ i, w i * A i) - (∑ i, v i * A i) =
      R * ((∑ i, w i * B i) - (∑ i, v i * B i)) := by
  simp only [ratio, mul_sub, Finset.mul_sum, mul_left_comm R]

/-- In particular, strictly opposite slopes at fixed volume are impossible. -/
theorem noOpposite (A B w v : ι → ℝ) {R : ℝ}
    (pos : 0 < R) (ratio : ∀ i, A i = R * B i) :
    0 ≤ ((∑ i, w i * A i) - (∑ i, v i * A i)) *
        ((∑ i, w i * B i) - (∑ i, v i * B i)) := by
  rw [meanChange A B w v ratio, mul_assoc]
  exact mul_nonneg pos.le (mul_self_nonneg _)

assert_no_sorry strip
assert_no_sorry areaRatio
assert_no_sorry meanChange
assert_no_sorry noOpposite

end ReciprocalSeam.QStrip
