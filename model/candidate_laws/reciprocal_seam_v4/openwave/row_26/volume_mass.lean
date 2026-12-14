import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
A finite symmetric conductance graph. F may be the squared lapse. The data
identifying the graph, lapse, source and physical flux normalization are
separate hypotheses of the optical application.
-/
namespace ReciprocalSeam.VolumeMass

variable {α : Type*} [Fintype α]

/-- Positive graph Laplacian for nonnegative symmetric conductances. -/
def L (w : α → α → ℝ) (f : α → ℝ) (i : α) : ℝ :=
  ∑ j, w i j * (f i - f j)

/-- Reciprocity alone suffices for summation by parts. -/
theorem green (w : α → α → ℝ) (F U : α → ℝ) (hw : ∀ i j, w i j = w j i) :
    ∑ i, U i * L w F i = ∑ i, F i * L w U i := by
  simp only [L, Finset.mul_sum, mul_sub, Finset.sum_sub_distrib]
  congr 1
  · apply Finset.sum_congr rfl
    intro i _
    apply Finset.sum_congr rfl
    intro j _
    ring
  · rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i _
    apply Finset.sum_congr rfl
    intro j _
    rw [hw j i]
    ring

variable [DecidableEq α]

/-- Exact correction if the test function is only approximately harmonic.
The inner boundary consists of the remaining boundary vertices. -/
theorem flux_balance (w : α → α → ℝ) (F U : α → ℝ) (outer boundary : Finset α)
    (hw : ∀ i j, w i j = w j i) (sub : outer ⊆ boundary)
    (ho : ∀ i ∈ outer, U i = 1) (hi : ∀ i ∈ boundary \ outer, U i = 0) :
    (∑ i ∈ outer, L w F i) - (∑ i ∈ boundary, F i * L w U i) =
      ∑ i ∈ boundaryᶜ, (F i * L w U i - U i * L w F i) := by
  have total := green w F U hw
  rw [← Finset.sum_add_sum_compl boundary, ← Finset.sum_add_sum_compl boundary] at total
  have restrict : ∑ i ∈ boundary, U i * L w F i = ∑ i ∈ outer, L w F i := by
    rw [← Finset.sum_sdiff sub]
    have zero : ∑ i ∈ boundary \ outer, U i * L w F i = 0 :=
      Finset.sum_eq_zero fun i h => by rw [hi i h, zero_mul]
    rw [zero, zero_add]
    exact Finset.sum_congr rfl fun i h => by rw [ho i h, one_mul]
  rw [restrict] at total
  rw [Finset.sum_sub_distrib]
  linarith

theorem outer_flux (w : α → α → ℝ) (F U : α → ℝ) (outer boundary : Finset α)
    (hw : ∀ i j, w i j = w j i) (sub : outer ⊆ boundary)
    (ho : ∀ i ∈ outer, U i = 1) (hi : ∀ i ∈ boundary \ outer, U i = 0)
    (harmonic : ∀ i ∈ boundaryᶜ, L w U i = 0) :
    ∑ i ∈ outer, L w F i =
      (∑ i ∈ boundary, F i * L w U i) - ∑ i ∈ boundaryᶜ, U i * L w F i := by
  have h := flux_balance w F U outer boundary hw sub ho hi
  rw [Finset.sum_sub_distrib] at h
  have zero : ∑ i ∈ boundaryᶜ, F i * L w U i = 0 :=
    Finset.sum_eq_zero fun i h => by rw [harmonic i h, mul_zero]
  rw [zero] at h
  linarith

/-- Allow errors in both interior equations. The bound on U is an input. -/
theorem flux_error (w : α → α → ℝ) (F U : α → ℝ) (outer boundary : Finset α)
    (hw : ∀ i j, w i j = w j i) (sub : outer ⊆ boundary)
    (ho : ∀ i ∈ outer, U i = 1) (hi : ∀ i ∈ boundary \ outer, U i = 0)
    (bounded : ∀ i ∈ boundaryᶜ, |U i| ≤ 1) :
    |(∑ i ∈ outer, L w F i) - (∑ i ∈ boundary, F i * L w U i)| ≤
      ∑ i ∈ boundaryᶜ, (|F i| * |L w U i| + |L w F i|) := by
  rw [flux_balance w F U outer boundary hw sub ho hi]
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun i h => ?_)
  refine (abs_sub _ _).trans ?_
  rw [abs_mul, abs_mul]
  exact add_le_add le_rfl (mul_le_of_le_one_left (abs_nonneg _) (bounded i h))

assert_no_sorry outer_flux
assert_no_sorry flux_error

end ReciprocalSeam.VolumeMass
