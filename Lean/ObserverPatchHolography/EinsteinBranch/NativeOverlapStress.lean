import Mathlib
import Mathlib.Util.AssertNoSorry

/-! Conserved completion of a regional modular reading.
The spectral basis and the physical interpretation are explicit inputs.
-/
namespace OPH.EinsteinBranch.NativeOverlapStress
open scoped BigOperators
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

noncomputable def spectralPinch (energy : ι → ℝ) (K : ι → ι → ℂ) (i j : ι) : ℂ :=
  if energy i = energy j then K i j else 0

def SpectrallyConserved (energy : ι → ℝ) (A : ι → ι → ℂ) : Prop :=
  ∀ i j, (energy i : ℂ) * A i j = A i j * (energy j : ℂ)

theorem spectralPinch_conserved (energy : ι → ℝ) (K : ι → ι → ℂ) :
    SpectrallyConserved energy (spectralPinch energy K) := by
  intro i j
  classical
  by_cases h : energy i = energy j
  · simp only [spectralPinch, if_pos h, h]
    ring
  · simp [spectralPinch, h]

theorem conserved_offdiagonal_zero (energy : ι → ℝ) (A : ι → ι → ℂ)
    (h : SpectrallyConserved energy A) (i j : ι) (hne : energy i ≠ energy j) :
    A i j = 0 := by
  have hz : ((energy i : ℂ) - (energy j : ℂ)) * A i j = 0 := by
    calc
      _ = (energy i : ℂ) * A i j - A i j * (energy j : ℂ) := by ring
      _ = 0 := sub_eq_zero.mpr (h i j)
  apply (mul_eq_zero.mp hz).resolve_left
  exact sub_ne_zero.mpr (by exact_mod_cast hne)

noncomputable def squareDistance (A B : ι → ι → ℂ) : ℝ :=
  ∑ i, ∑ j, Complex.normSq (A i j - B i j)

theorem squareDistance_nonneg (A B : ι → ι → ℂ) : 0 ≤ squareDistance A B := by
  unfold squareDistance
  exact Finset.sum_nonneg (fun _ _ => Finset.sum_nonneg (fun _ _ => Complex.normSq_nonneg _))

/-- Orthogonal frequency blocks give the Hilbert--Schmidt Pythagorean identity. -/
theorem spectralPinch_pythagoras (energy : ι → ℝ) (K A : ι → ι → ℂ)
    (ha : SpectrallyConserved energy A) :
    squareDistance K A = squareDistance K (spectralPinch energy K) +
      squareDistance (spectralPinch energy K) A := by
  classical
  have term : ∀ i j, Complex.normSq (K i j - A i j) =
      Complex.normSq (K i j - spectralPinch energy K i j) +
      Complex.normSq (spectralPinch energy K i j - A i j) := by
    intro i j
    by_cases h : energy i = energy j
    · simp [spectralPinch, h]
    · have hz := conserved_offdiagonal_zero energy A ha i j h
      simp [spectralPinch, h, hz]
  simp only [squareDistance, term, Finset.sum_add_distrib]

theorem spectralPinch_minimizes (energy : ι → ℝ) (K A : ι → ι → ℂ)
    (ha : SpectrallyConserved energy A) :
    squareDistance K (spectralPinch energy K) ≤ squareDistance K A := by
  rw [spectralPinch_pythagoras energy K A ha]
  linarith [squareDistance_nonneg (spectralPinch energy K) A]

/-- Scalar consequence of the finite-window boundary commutator identity. -/
theorem window_rate_bound (start finish low high duration rate : ℝ)
    (ht : 0 < duration) (hs : low ≤ start) (hS : start ≤ high)
    (hf : low ≤ finish) (hF : finish ≤ high)
    (hr : rate = (finish - start) / duration) :
    |rate| ≤ (high - low) / duration := by
  rw [hr, abs_div, abs_of_pos ht]
  apply (div_le_div_iff_of_pos_right ht).2
  exact abs_le.mpr ⟨by linarith, by linarith⟩

/-- Ordinary calibration and a held collar test with propagated errors. -/
theorem common_gain_cross_bound (ordinary collar sourceOrdinary sourceCollar gain
    errorOrdinary errorCollar : ℝ)
    (ho : |gain * ordinary - sourceOrdinary| ≤ errorOrdinary)
    (hc : |gain * collar - sourceCollar| ≤ errorCollar) :
    |sourceOrdinary * collar - sourceCollar * ordinary| ≤
      |collar| * errorOrdinary + |ordinary| * errorCollar := by
  have he : sourceOrdinary * collar - sourceCollar * ordinary =
      ordinary * (gain * collar - sourceCollar) -
        collar * (gain * ordinary - sourceOrdinary) := by ring
  rw [he]
  calc
    _ ≤ |ordinary * (gain * collar - sourceCollar)| +
        |collar * (gain * ordinary - sourceOrdinary)| := abs_sub _ _
    _ = |ordinary| * |gain * collar - sourceCollar| +
        |collar| * |gain * ordinary - sourceOrdinary| := by rw [abs_mul, abs_mul]
    _ ≤ |ordinary| * errorCollar + |collar| * errorOrdinary :=
      add_le_add (mul_le_mul_of_nonneg_left hc (abs_nonneg _))
        (mul_le_mul_of_nonneg_left ho (abs_nonneg _))
    _ = _ := add_comm _ _

assert_no_sorry spectralPinch_conserved
assert_no_sorry spectralPinch_pythagoras
assert_no_sorry spectralPinch_minimizes
assert_no_sorry window_rate_bound
assert_no_sorry common_gain_cross_bound
#print axioms spectralPinch_minimizes
#print axioms window_rate_bound
#print axioms common_gain_cross_bound


/-- Zero squared Hilbert--Schmidt distance identifies the complete reading. -/
theorem squareDistance_eq_zero_iff (A B : ι → ι → ℂ) :
    squareDistance A B = 0 ↔ A = B := by
  constructor
  · intro hz
    funext i j
    have hi : (∑ j, Complex.normSq (A i j - B i j)) ≤ squareDistance A B := by
      exact Finset.single_le_sum
        (fun a _ => Finset.sum_nonneg (fun b _ => Complex.normSq_nonneg (A a b - B a b)))
        (Finset.mem_univ i)
    have hj : Complex.normSq (A i j - B i j) ≤
        ∑ j, Complex.normSq (A i j - B i j) := by
      exact Finset.single_le_sum (fun a _ => Complex.normSq_nonneg (A i a - B i a))
        (Finset.mem_univ j)
    have he : Complex.normSq (A i j - B i j) = 0 :=
      le_antisymm (by linarith) (Complex.normSq_nonneg _)
    exact sub_eq_zero.mp (Complex.normSq_eq_zero.mp he)
  · intro h
    subst B
    simp [squareDistance]

/-- The least-change conserved completion is unique in its supplied spectral basis. -/
theorem spectralPinch_unique (energy : ι → ℝ) (K A : ι → ι → ℂ)
    (ha : SpectrallyConserved energy A)
    (hmin : squareDistance K A = squareDistance K (spectralPinch energy K)) :
    A = spectralPinch energy K := by
  have hp := spectralPinch_pythagoras energy K A ha
  have hz : squareDistance (spectralPinch energy K) A = 0 := by linarith
  exact ((squareDistance_eq_zero_iff _ _).mp hz).symm

assert_no_sorry spectralPinch_unique
#print axioms spectralPinch_unique

noncomputable def leftUnit (a b : Fin 2) :
    Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ :=
  Matrix.kronecker (Matrix.single a b 1) 1

noncomputable def rightUnit (a b : Fin 2) :
    Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ :=
  Matrix.kronecker 1 (Matrix.single a b 1)

theorem leftUnit_mul_rightUnit (a b c d : Fin 2) :
    leftUnit a b * rightUnit c d = Matrix.single (a,c) (b,d) 1 := by
  unfold leftUnit rightUnit
  have h := Matrix.mul_kronecker_mul (Matrix.single a b (1 : ℂ))
    (1 : Matrix (Fin 2) (Fin 2) ℂ) (1 : Matrix (Fin 2) (Fin 2) ℂ)
    (Matrix.single c d (1 : ℂ))
  simpa only [Matrix.mul_one, Matrix.one_mul, Matrix.single_kronecker_single, mul_one]
    using h.symm

/-- The native marked orbital blocks expose all four matrix units of each
head coin. A conserved head-only reading therefore is sector-scalar. The
native-block premise is checked directly against the integer Hamiltonian. -/
theorem head_only_commutant_scalar
    (B : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ)
    (hl : ∀ a b, Commute (leftUnit a b) B)
    (hr : ∀ a b, Commute (rightUnit a b) B) :
    ∃ c : ℂ, B = Matrix.scalar (Fin 2 × Fin 2) c := by
  have hunit : ∀ i j : Fin 2 × Fin 2, Commute (Matrix.single i j 1) B := by
    rintro ⟨a,c⟩ ⟨b,d⟩
    rw [← leftUnit_mul_rightUnit]
    change (leftUnit a b * rightUnit c d) * B = B * (leftUnit a b * rightUnit c d)
    calc
      _ = leftUnit a b * (rightUnit c d * B) := mul_assoc _ _ _
      _ = leftUnit a b * (B * rightUnit c d) := by rw [(hr c d).eq]
      _ = (leftUnit a b * B) * rightUnit c d := (mul_assoc _ _ _).symm
      _ = (B * leftUnit a b) * rightUnit c d := by rw [(hl a b).eq]
      _ = _ := mul_assoc _ _ _
  obtain ⟨c,hc⟩ := Matrix.mem_range_scalar_iff_commute_single'.mpr hunit
  exact ⟨c,hc.symm⟩

/-- A sector-scalar reading is blind to every collar intervention preserving
all reversal-sector weights, including correlated mixed preparations. -/
theorem sector_scalar_collar_zero {β : Type*} [Fintype β]
    (weights : β → ℂ) (D : β → ι → ℂ)
    (h : ∀ b, ∑ i, D b i = 0) :
    ∑ b, ∑ i, weights b * D b i = 0 := by
  simp_rw [← Finset.mul_sum, h, mul_zero]
  simp

assert_no_sorry head_only_commutant_scalar
assert_no_sorry sector_scalar_collar_zero
#print axioms head_only_commutant_scalar
#print axioms sector_scalar_collar_zero
end OPH.EinsteinBranch.NativeOverlapStress

