import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.FiniteDimensional.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! Finite steps in the rank-two matter argument. The representation decomposition,
calibration of root gaps, rank-one factorisations of conjugate generators, and
identification of the measured electric operator are inputs to these lemmas. -/
namespace OPH.RankTwoCharge

/-- Two distinct weak weights leave a nonzero weight in each colour row
of a tensor-product block. Different rows refer to independent eigenvectors. -/
theorem mixed_row_witness {ι : Type*} (c : ι → ℝ) {w₀ w₁ z : ℝ} (hne : w₀ ≠ w₁) :
    ∃ pick : ι → Bool, ∀ i, c i + (if pick i then w₀ else w₁) + z ≠ 0 := by
  classical
  refine ⟨fun i => decide (c i + w₀ + z ≠ 0), ?_⟩
  intro i
  by_cases h : c i + w₀ + z = 0
  · simp [h]
    intro h₁
    apply hne
    linarith
  · simp [h]

/-- A mixed block costs at least three ranks. Separate active colour and weak
blocks each cost at least one. The total bound excludes any additional response. -/
theorem active_costs {colour weak mixed other : ℕ}
    (hr : colour + weak + mixed + other ≤ 2)
    (hm : mixed = 0 ∨ 3 ≤ mixed)
    (hc : 0 < colour ∨ 0 < mixed) (hw : 0 < weak ∨ 0 < mixed) :
    colour = 1 ∧ weak = 1 ∧ mixed = 0 ∧ other = 0 := by omega

/-- A normalized nonzero root transition connects two eigenvalues separated by
one. If zero and a single value exhaust the eigenvalues, that value is signed unit. -/
theorem unit_of_gap {a x y : ℝ} (hx : x = 0 ∨ x = a) (hy : y = 0 ∨ y = a)
    (hgap : y - x = 1) : a = 1 ∨ a = -1 := by
  rcases hx with hx | hx <;> rcases hy with hy | hy <;>
    first | (left; linarith) | (right; linarith)

/-- k conjugate rank-one maps sum to a nonzero scalar identity. Factoring
each into an output vector and a linear functional bounds the block dimension. -/
theorem conjugate_dimension {K V : Type*} [Field K] [AddCommGroup V] [Module K V]
    [FiniteDimensional K V] {k : ℕ} (out : Fin k → V) (test : Fin k → (V →ₗ[K] K))
    {scalar : K} (hScalar : scalar ≠ 0)
    (h : ∀ x, (∑ i, test i x • out i) = scalar • x) :
    Module.finrank K V ≤ k := by
  let F : V →ₗ[K] (Fin k → K) := LinearMap.pi test
  have hinj : Function.Injective F := by
    intro x y heq
    have hxy : scalar • x = scalar • y := by
      rw [← h x, ← h y]
      exact Finset.sum_congr rfl fun i _ =>
        congrArg (fun t : K => t • out i) (congrFun heq i)
    have hc := congrArg (fun u : V => scalar⁻¹ • u) hxy
    simpa [smul_smul, hScalar] using hc
  simpa using LinearMap.finrank_le_finrank_of_injective (f := F) hinj

/-- After the colour dimension is known to be three, the trace of the
rank-one response gives the common electric shift on its three levels. -/
theorem colour_third {q a : ℝ} (trace : 3 * q = a) (sign : a = 1 ∨ a = -1) :
    q = 1 / 3 ∨ q = -(1 / 3) := by
  rcases sign with hp | hm
  · left; linarith
  · right; linarith

/-- Signed sums of either allowed colour orientation and either weak orientation
are in thirds. The integer coefficients include conjugate preparations. -/
theorem generated_thirds {q w : ℝ} (hq : q = 1 / 3 ∨ q = -(1 / 3))
    (hw : w = 1 ∨ w = -1) (m n : ℤ) :
    ∃ z : ℤ, (m : ℝ) * q + (n : ℝ) * w = (z : ℝ) / 3 := by
  rcases hq with hp | hm <;> rcases hw with hp' | hm' <;> subst q <;> subst w
  · refine ⟨m + 3*n, ?_⟩; push_cast; ring
  · refine ⟨m - 3*n, ?_⟩; push_cast; ring
  · refine ⟨-m + 3*n, ?_⟩; push_cast; ring
  · refine ⟨-m - 3*n, ?_⟩; push_cast; ring

theorem no_odd_half {e : ℝ} (thirds : ∃ z : ℤ, e = (z : ℝ) / 3) (k : ℤ) :
    e ≠ (2 * (k : ℝ) + 1) / 2 := by
  obtain ⟨z, rfl⟩ := thirds
  intro he
  have h : 2 * (z : ℝ) = 3 * (2 * (k : ℝ) + 1) := by linarith
  have hint : (2:ℤ) * z = 3 * (2*k+1) := by exact_mod_cast h
  omega

/-- Any number of independently signed or conjugated contributions can be
collected into a net colour multiplicity c and a whole weak contribution w. -/
noncomputable def netCharge (c w : ℤ) : ℝ := (c : ℝ) / 3 + (w : ℝ)

theorem net_whole_iff (c w : ℤ) :
    (∃ n : ℤ, netCharge c w = (n : ℝ)) ↔ c % 3 = 0 := by
  constructor
  · rintro ⟨n, h⟩
    unfold netCharge at h
    have hReal : (c : ℝ) = 3 * ((n : ℝ) - (w : ℝ)) := by linarith
    have hInt : c = 3 * (n - w) := by exact_mod_cast hReal
    omega
  · intro h
    refine ⟨c / 3 + w, ?_⟩
    have hInt : c = 3 * (c / 3) := by omega
    have hReal : (c : ℝ) = 3 * ((c / 3 : ℤ) : ℝ) := by exact_mod_cast hInt
    unfold netCharge
    push_cast
    linarith

theorem balanced_signs {colour weak : ℝ} (trace : colour + weak = 0)
    (unit : colour = 1 ∨ colour = -1) :
    (colour = 1 ∧ weak = -1) ∨ (colour = -1 ∧ weak = 1) := by
  rcases unit with hp | hm
  · exact Or.inl ⟨hp, by linarith⟩
  · exact Or.inr ⟨hm, by linarith⟩

end OPH.RankTwoCharge
