import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.BigOperators.Group.List.Basic
import Mathlib.Analysis.Complex.Basic
import Mathlib.Data.Fintype.BigOperators
import Mathlib.LinearAlgebra.Matrix.ConjTranspose
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Agreement energy of two recorded signs and sector phases

WHAT IS PROVED.  Part one is arithmetic on two recorded signs.  A word is a pair
`(a, b)` in `Fin 2 × Fin 2`, and `agree w` is `1` when the two signs are equal
and `0` otherwise.  The ensemble `p0` has weight `1/4` on every word.  The
ensemble `p1` has weight `3/8` on a word with equal signs and `1/8` on a word
with unequal signs.  For an energy assignment `E` the mean is
`mean p E = ∑ w, p w * E w`.

* Under both ensembles each sign takes each value with probability `1/2`.  The
  agreement probability is `1/2` under `p0` and `3/4` under `p1`
  (`marginals_uniform`, `ensembles_normalized`).
* `mean p1 E - mean p0 E = (E (0,0) - E (0,1) - E (1,0) + E (1,1)) / 8`
  (`connected_contrast`).
* For `E0 + χ * agree` the contrast exceeds the contrast of `E0` by `χ / 4`
  (`agreement_shift`).
* An assignment `hA a + hB b` has zero connected combination and zero contrast
  (`additive_cancels`, `additive_contrast_zero`).
* Let `W1 = E (0,0) - E (0,1)` and `W2 = E (1,1) - E (1,0)` be the stroke
  energies of `E = E0 + χ * agree`, and let `D0` be the sum of the same two
  differences of `E0`.  Then `χ = (W1 + W2 - D0) / 2`, and the extra contrast
  is `(W1 + W2 - D0) / 8` (`two_stroke_identity`).  Readings within `e1`, `e2`,
  `e0` of `W1`, `W2`, `D0` give the estimate `(w1 + w2 - d0) / 8` within
  `(e1 + e2 + e0) / 8` of the extra contrast, and the estimate
  `(w1 + w2 - d0) / 2` within `(e1 + e2 + e0) / 2` of `χ` (`two_stroke_error`,
  `two_stroke_error_coefficient`).

Part two is matrix algebra over `ℂ` on an index type `σ × n` with a sector
label in `σ` and an internal label in `n`.  A matrix is sector preserving when
its entries between different sectors vanish.  For `φ : σ → ℂ` the matrix
`sectorPhase φ` is diagonal with entry `φ s` at `(s, i)`.

* `sectorPhase φ` commutes with every sector-preserving matrix
  (`sector_phase_commutes`).
* For unimodular `φ` and sector-preserving `ρ`,
  `sectorPhase φ * ρ * (sectorPhase φ)ᴴ = ρ` (`sector_phase_invisible`).
* Products and conjugate transposes of sector-preserving matrices are sector
  preserving (`sector_preserving_mul`, `sector_preserving_conjTranspose`).
* For a list of steps `(φ k, K k)` with unimodular phases and sector-preserving
  `K k`, write `D k = sectorPhase (φ k)`.  The operators
  `A = (D m * K m) * … * (D 1 * K 1)` and `A0 = K m * … * K 1` satisfy
  `A * ρ * Aᴴ = A0 * ρ * A0ᴴ` for every sector-preserving `ρ`
  (`branch_invariant`, by induction on the list).  The trace of the branch
  density is the same as well (`branch_probability_invariant`).
  `branch_invariant_of_norm_one` states the phases by `‖φ s‖ = 1`.
* With two sectors and a one-point internal index, the state with every entry
  `1/2` is a pure state (`controlState_pure`).  The phases `1, -1` change it.
  The effect equal to the state has probability `1` on the state and `0` on
  the phased state (`coherent_control`).

USE.  The agreement energy `χ` is the part of an energy assignment that depends
on whether two recorded signs agree.  The two ensembles have the same
statistics for each single sign, and every energy that is a sum of one term per
sign has the same mean in both.  The contrast of the two means reads the
connected part alone, and the agreement energy moves it by `χ / 4`.  The two
strokes set the second sign equal to the first at both values of the first
sign.  Their energy changes, compared with the same two changes of the
reference assignment, read `χ` and the extra contrast.  `two_stroke_error`
carries the allowances of the three readings to the estimate.

Part two concerns a record law whose steps preserve the sector.  A phase
assigned to each sector at each step, such as the phase accumulated from a
sector energy, leaves every branch density and every outcome probability of a
block-diagonal state unchanged.  Records produced by sector-preserving steps on
such a state do not determine the assignment.  `coherent_control` exhibits a
comparison that does.  A state with coherence between two sectors changes under
the sector phase, and one effect separates the two states with certainty.

DECLARED INPUTS.  The ensembles, the energy assignment `E`, the reference
assignment `E0`, the coefficient `χ`, the stroke readings with their
allowances, the sector phases, the step matrices and the state enter as
functions, numbers and matrices.  The module proves finite algebra.  It does
not establish that a physical record is drawn from either ensemble, that an
energy assignment has the form `E0 + χ * agree`, that recorded steps preserve
the sector, that the phases of a physical process are unimodular, or that a
recorded frequency equals one of the traces.

Axiom audit.  The module adds no axiom and uses no native decision procedure.
The audit lines at the end of the file show at most `propext`,
`Classical.choice` and `Quot.sound`.
-/

namespace OPH.EinsteinBranch.AgreementEnergy

noncomputable section

/-! ## Two recorded signs and two ensembles -/

/-- A word of two recorded signs. -/
abbrev Word := Fin 2 × Fin 2

/-- The agreement indicator: `1` on a word with equal signs and `0` on a word
with unequal signs. -/
def agree (w : Word) : ℝ := if w.1 = w.2 then 1 else 0

/-- The uniform ensemble: weight `1/4` on every word. -/
def p0 (_ : Word) : ℝ := 1 / 4

/-- The correlated ensemble: weight `3/8` on a word with equal signs and `1/8`
on a word with unequal signs. -/
def p1 (w : Word) : ℝ := if w.1 = w.2 then 3 / 8 else 1 / 8

/-- The ensemble mean `∑ w, p w * E w` of an energy assignment. -/
def mean (p E : Word → ℝ) : ℝ := ∑ w, p w * E w

/-- The ensemble mean written out over the four words. -/
theorem mean_expand (p E : Word → ℝ) :
    mean p E = p (0, 0) * E (0, 0) + p (0, 1) * E (0, 1) +
      p (1, 0) * E (1, 0) + p (1, 1) * E (1, 1) := by
  simp only [mean, Fintype.sum_prod_type, Fin.sum_univ_two]
  ring

/-- The correlated ensemble has weight `3/8` on a word with equal signs. -/
theorem p1_equal (a : Fin 2) : p1 (a, a) = 3 / 8 := by simp [p1]

/-- The correlated ensemble has weight `1/8` on the word `(0, 1)`. -/
theorem p1_zero_one : p1 (0, 1) = 1 / 8 := by simp [p1]

/-- The correlated ensemble has weight `1/8` on the word `(1, 0)`. -/
theorem p1_one_zero : p1 (1, 0) = 1 / 8 := by simp [p1]

/-- The agreement indicator is `1` on a word with equal signs. -/
theorem agree_equal (a : Fin 2) : agree (a, a) = 1 := by simp [agree]

/-- The agreement indicator is `0` on the word `(0, 1)`. -/
theorem agree_zero_one : agree (0, 1) = 0 := by simp [agree]

/-- The agreement indicator is `0` on the word `(1, 0)`. -/
theorem agree_one_zero : agree (1, 0) = 0 := by simp [agree]

/-- **Single-sign statistics coincide.**  Under both ensembles the first sign
and the second sign each take each value with probability `1/2`.  The
agreement probability is `1/2` under `p0` and `3/4` under `p1`. -/
theorem marginals_uniform :
    (∀ a : Fin 2, ∑ b, p0 (a, b) = 1 / 2) ∧ (∀ b : Fin 2, ∑ a, p0 (a, b) = 1 / 2) ∧
      (∀ a : Fin 2, ∑ b, p1 (a, b) = 1 / 2) ∧ (∀ b : Fin 2, ∑ a, p1 (a, b) = 1 / 2) ∧
      mean p0 agree = 1 / 2 ∧ mean p1 agree = 3 / 4 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro a
    rw [Fin.sum_univ_two]
    unfold p0
    norm_num
  · intro b
    rw [Fin.sum_univ_two]
    unfold p0
    norm_num
  · intro a
    rw [Fin.sum_univ_two]
    fin_cases a
    · show p1 (0, 0) + p1 (0, 1) = 1 / 2
      rw [p1_equal, p1_zero_one]
      norm_num
    · show p1 (1, 0) + p1 (1, 1) = 1 / 2
      rw [p1_one_zero, p1_equal]
      norm_num
  · intro b
    rw [Fin.sum_univ_two]
    fin_cases b
    · show p1 (0, 0) + p1 (1, 0) = 1 / 2
      rw [p1_equal, p1_one_zero]
      norm_num
    · show p1 (0, 1) + p1 (1, 1) = 1 / 2
      rw [p1_zero_one, p1_equal]
      norm_num
  · rw [mean_expand, agree_equal, agree_equal, agree_zero_one, agree_one_zero]
    unfold p0
    norm_num
  · rw [mean_expand, agree_equal, agree_equal, agree_zero_one, agree_one_zero,
      p1_equal, p1_equal]
    norm_num

/-- Both ensembles have total weight `1`. -/
theorem ensembles_normalized : ∑ w, p0 w = 1 ∧ ∑ w, p1 w = 1 := by
  constructor
  · simp only [Fintype.sum_prod_type, Fin.sum_univ_two]
    unfold p0
    norm_num
  · simp only [Fintype.sum_prod_type, Fin.sum_univ_two]
    rw [p1_equal, p1_equal, p1_zero_one, p1_one_zero]
    norm_num

/-! ## The contrast of the two ensemble means -/

/-- **Connected contrast.**  The difference of the two ensemble means of an
energy assignment is one eighth of its connected combination
`E (0,0) - E (0,1) - E (1,0) + E (1,1)`. -/
theorem connected_contrast (E : Word → ℝ) :
    mean p1 E - mean p0 E = (E (0, 0) - E (0, 1) - E (1, 0) + E (1, 1)) / 8 := by
  rw [mean_expand, mean_expand, p1_equal, p1_equal, p1_zero_one, p1_one_zero]
  unfold p0
  ring

/-- The energy assignment `E0 + χ * agree`: a reference assignment plus the
energy `χ` on every word with equal signs. -/
def withAgreement (E0 : Word → ℝ) (χ : ℝ) (w : Word) : ℝ := E0 w + χ * agree w

/-- **Agreement shift.**  Adding the agreement energy `χ` to a reference
assignment raises the ensemble contrast by `χ / 4`. -/
theorem agreement_shift (E0 : Word → ℝ) (χ : ℝ) :
    (mean p1 (withAgreement E0 χ) - mean p0 (withAgreement E0 χ)) -
      (mean p1 E0 - mean p0 E0) = χ / 4 := by
  rw [connected_contrast, connected_contrast]
  unfold withAgreement
  rw [agree_equal, agree_equal, agree_zero_one, agree_one_zero]
  ring

/-- **Additive assignments cancel.**  An assignment that is a sum of one term
per sign has zero connected combination. -/
theorem additive_cancels (hA hB : Fin 2 → ℝ) (E0 : Word → ℝ)
    (h : ∀ a b, E0 (a, b) = hA a + hB b) :
    E0 (0, 0) - E0 (0, 1) - E0 (1, 0) + E0 (1, 1) = 0 := by
  rw [h, h, h, h]
  ring

/-- An additive assignment has the same mean in both ensembles. -/
theorem additive_contrast_zero (hA hB : Fin 2 → ℝ) (E0 : Word → ℝ)
    (h : ∀ a b, E0 (a, b) = hA a + hB b) : mean p1 E0 - mean p0 E0 = 0 := by
  rw [connected_contrast, additive_cancels hA hB E0 h, zero_div]

/-! ## Two strokes -/

/-- The energy change of the stroke `01 → 00`.  The first sign is `0` and the
second sign is set equal to it. -/
def stroke1 (E : Word → ℝ) : ℝ := E (0, 0) - E (0, 1)

/-- The energy change of the stroke `10 → 11`.  The first sign is `1` and the
second sign is set equal to it. -/
def stroke2 (E : Word → ℝ) : ℝ := E (1, 1) - E (1, 0)

/-- **Two-stroke identity.**  Let `W1` and `W2` be the two stroke energies of
`E0 + χ * agree` and let `D0` be the sum of the two stroke energies of the
reference `E0`.  Then `χ = (W1 + W2 - D0) / 2`, and the extra ensemble contrast
of `agreement_shift` equals `(W1 + W2 - D0) / 8`. -/
theorem two_stroke_identity (E0 : Word → ℝ) (χ : ℝ) :
    χ = (stroke1 (withAgreement E0 χ) + stroke2 (withAgreement E0 χ) -
          (stroke1 E0 + stroke2 E0)) / 2 ∧
      (mean p1 (withAgreement E0 χ) - mean p0 (withAgreement E0 χ)) -
          (mean p1 E0 - mean p0 E0) =
        (stroke1 (withAgreement E0 χ) + stroke2 (withAgreement E0 χ) -
          (stroke1 E0 + stroke2 E0)) / 8 := by
  have hW : stroke1 (withAgreement E0 χ) + stroke2 (withAgreement E0 χ) -
      (stroke1 E0 + stroke2 E0) = 2 * χ := by
    unfold stroke1 stroke2 withAgreement
    rw [agree_equal, agree_equal, agree_zero_one, agree_one_zero]
    ring
  rw [agreement_shift, hW]
  constructor <;> ring

/-- **Two-stroke error.**  Readings `w1`, `w2` and `d0` within `e1`, `e2` and
`e0` of the two stroke energies and of the reference sum give the estimate
`(w1 + w2 - d0) / 8` within `(e1 + e2 + e0) / 8` of the extra ensemble
contrast. -/
theorem two_stroke_error (E0 : Word → ℝ) (χ w1 w2 d0 e1 e2 e0 : ℝ)
    (h1 : |w1 - stroke1 (withAgreement E0 χ)| ≤ e1)
    (h2 : |w2 - stroke2 (withAgreement E0 χ)| ≤ e2)
    (h0 : |d0 - (stroke1 E0 + stroke2 E0)| ≤ e0) :
    |(w1 + w2 - d0) / 8 -
        ((mean p1 (withAgreement E0 χ) - mean p0 (withAgreement E0 χ)) -
          (mean p1 E0 - mean p0 E0))| ≤ (e1 + e2 + e0) / 8 := by
  rw [(two_stroke_identity E0 χ).2]
  obtain ⟨l1, u1⟩ := abs_le.mp h1
  obtain ⟨l2, u2⟩ := abs_le.mp h2
  obtain ⟨l0, u0⟩ := abs_le.mp h0
  exact abs_le.mpr ⟨by linarith, by linarith⟩

/-- The same three readings give the estimate `(w1 + w2 - d0) / 2` within
`(e1 + e2 + e0) / 2` of the agreement energy `χ`. -/
theorem two_stroke_error_coefficient (E0 : Word → ℝ) (χ w1 w2 d0 e1 e2 e0 : ℝ)
    (h1 : |w1 - stroke1 (withAgreement E0 χ)| ≤ e1)
    (h2 : |w2 - stroke2 (withAgreement E0 χ)| ≤ e2)
    (h0 : |d0 - (stroke1 E0 + stroke2 E0)| ≤ e0) :
    |(w1 + w2 - d0) / 2 - χ| ≤ (e1 + e2 + e0) / 2 := by
  have hχ := (two_stroke_identity E0 χ).1
  obtain ⟨l1, u1⟩ := abs_le.mp h1
  obtain ⟨l2, u2⟩ := abs_le.mp h2
  obtain ⟨l0, u0⟩ := abs_le.mp h0
  exact abs_le.mpr ⟨by linarith, by linarith⟩

/-! ## Sector phases -/

open Matrix

/-- A matrix on the index type `σ × n` is sector preserving when every entry
between two different sectors is zero. -/
def SectorPreserving {σ n : Type*} (K : Matrix (σ × n) (σ × n) ℂ) : Prop :=
  ∀ s i s' j, s ≠ s' → K (s, i) (s', j) = 0

/-- The sector phase matrix: diagonal, with entry `φ s` at every index `(s, i)`
of the sector `s`. -/
def sectorPhase {σ n : Type*} [DecidableEq σ] [DecidableEq n] (φ : σ → ℂ) :
    Matrix (σ × n) (σ × n) ℂ :=
  Matrix.diagonal fun x => φ x.1

/-- A complex number of norm `1` satisfies `z * star z = 1`. -/
theorem unimodular_of_norm_one (z : ℂ) (h : ‖z‖ = 1) : z * star z = 1 := by
  rw [Complex.star_def, Complex.mul_conj, Complex.normSq_eq_norm_sq, h]
  norm_num

/-- Conjugation by a sector phase multiplies the entry at `(x, y)` by
`φ x.1 * star (φ y.1)`. -/
theorem sectorPhase_conj_apply {σ n : Type*} [Fintype σ] [DecidableEq σ] [Fintype n]
    [DecidableEq n] (φ : σ → ℂ) (ρ : Matrix (σ × n) (σ × n) ℂ) (x y : σ × n) :
    (sectorPhase φ * ρ * (sectorPhase φ)ᴴ : Matrix (σ × n) (σ × n) ℂ) x y =
      φ x.1 * ρ x y * star (φ y.1) := by
  unfold sectorPhase
  rw [Matrix.diagonal_conjTranspose, Matrix.mul_diagonal, Matrix.diagonal_mul, Pi.star_apply]

/-- **Sector phases commute with sector-preserving matrices.**  The statement
needs no condition on the phases. -/
theorem sector_phase_commutes {σ n : Type*} [Fintype σ] [DecidableEq σ] [Fintype n]
    [DecidableEq n] (φ : σ → ℂ) (K : Matrix (σ × n) (σ × n) ℂ) (hK : SectorPreserving K) :
    sectorPhase φ * K = K * sectorPhase φ := by
  ext ⟨s, i⟩ ⟨s', j⟩
  unfold sectorPhase
  rw [Matrix.diagonal_mul, Matrix.mul_diagonal]
  by_cases h : s = s'
  · subst h
    exact mul_comm _ _
  · rw [hK s i s' j h, mul_zero, zero_mul]

/-- **Sector phases are invisible on block-diagonal states.**  For unimodular
phases and a sector-preserving `ρ`, conjugation by the sector phase returns
`ρ`. -/
theorem sector_phase_invisible {σ n : Type*} [Fintype σ] [DecidableEq σ] [Fintype n]
    [DecidableEq n] (φ : σ → ℂ) (hφ : ∀ s, φ s * star (φ s) = 1)
    (ρ : Matrix (σ × n) (σ × n) ℂ) (hρ : SectorPreserving ρ) :
    sectorPhase φ * ρ * (sectorPhase φ)ᴴ = ρ := by
  ext ⟨s, i⟩ ⟨s', j⟩
  rw [sectorPhase_conj_apply]
  by_cases h : s = s'
  · subst h
    show φ s * ρ (s, i) (s, j) * star (φ s) = ρ (s, i) (s, j)
    rw [mul_right_comm, hφ s, one_mul]
  · rw [hρ s i s' j h, mul_zero, zero_mul]

/-- The identity matrix is sector preserving. -/
theorem sector_preserving_one {σ n : Type*} [DecidableEq σ] [DecidableEq n] :
    SectorPreserving (1 : Matrix (σ × n) (σ × n) ℂ) := by
  intro s i s' j h
  exact Matrix.one_apply_ne fun heq => h (congrArg Prod.fst heq)

/-- **Products.**  The product of two sector-preserving matrices is sector
preserving. -/
theorem sector_preserving_mul {σ n : Type*} [Fintype σ] [Fintype n]
    (K L : Matrix (σ × n) (σ × n) ℂ) (hK : SectorPreserving K) (hL : SectorPreserving L) :
    SectorPreserving (K * L) := by
  intro s i s' j hss
  rw [Matrix.mul_apply]
  apply Finset.sum_eq_zero
  rintro ⟨t, k⟩ _
  by_cases ht : s = t
  · subst ht
    rw [hL s k s' j hss, mul_zero]
  · rw [hK s i t k ht, zero_mul]

/-- The conjugate transpose of a sector-preserving matrix is sector
preserving. -/
theorem sector_preserving_conjTranspose {σ n : Type*}
    (K : Matrix (σ × n) (σ × n) ℂ) (hK : SectorPreserving K) : SectorPreserving Kᴴ := by
  intro s i s' j h
  rw [Matrix.conjTranspose_apply, hK s' j s i (Ne.symm h), star_zero]

/-! ## Branch densities of a sector-preserving record law -/

/-- The branch operator with sector phases.  The head of the list is the last
step applied: for the list `[(φ m, K m), …, (φ 1, K 1)]` the operator is
`(sectorPhase (φ m) * K m) * … * (sectorPhase (φ 1) * K 1)`. -/
def phasedBranch {σ n : Type*} [Fintype σ] [DecidableEq σ] [Fintype n] [DecidableEq n]
    (steps : List ((σ → ℂ) × Matrix (σ × n) (σ × n) ℂ)) : Matrix (σ × n) (σ × n) ℂ :=
  (steps.map fun x => sectorPhase x.1 * x.2).prod

/-- The branch operator without sector phases: `K m * … * K 1` for the same
list. -/
def plainBranch {σ n : Type*} [Fintype σ] [DecidableEq σ] [Fintype n] [DecidableEq n]
    (steps : List ((σ → ℂ) × Matrix (σ × n) (σ × n) ℂ)) : Matrix (σ × n) (σ × n) ℂ :=
  (steps.map fun x => x.2).prod

/-- A product of sector-preserving steps is sector preserving. -/
theorem plainBranch_sectorPreserving {σ n : Type*} [Fintype σ] [DecidableEq σ] [Fintype n]
    [DecidableEq n] (steps : List ((σ → ℂ) × Matrix (σ × n) (σ × n) ℂ))
    (hK : ∀ x ∈ steps, SectorPreserving x.2) : SectorPreserving (plainBranch steps) := by
  induction steps with
  | nil => exact sector_preserving_one
  | cons x l ih =>
    rw [List.forall_mem_cons] at hK
    have hq : plainBranch (x :: l) = x.2 * plainBranch l := by
      simp only [plainBranch, List.map_cons, List.prod_cons]
    rw [hq]
    exact sector_preserving_mul _ _ hK.1 (ih hK.2)

/-- **Branch invariance.**  For a list of steps `(φ k, K k)` with unimodular
phases and sector-preserving `K k`, and for a sector-preserving `ρ`, the
branch density `A * ρ * Aᴴ` is the same with and without the sector phases.
The proof is an induction on the list.  Each step uses that the density of the
shorter list is sector preserving, so the outermost sector phase cancels. -/
theorem branch_invariant {σ n : Type*} [Fintype σ] [DecidableEq σ] [Fintype n]
    [DecidableEq n] (steps : List ((σ → ℂ) × Matrix (σ × n) (σ × n) ℂ))
    (hφ : ∀ x ∈ steps, ∀ s, x.1 s * star (x.1 s) = 1)
    (hK : ∀ x ∈ steps, SectorPreserving x.2)
    (ρ : Matrix (σ × n) (σ × n) ℂ) (hρ : SectorPreserving ρ) :
    phasedBranch steps * ρ * (phasedBranch steps)ᴴ =
      plainBranch steps * ρ * (plainBranch steps)ᴴ := by
  induction steps with
  | nil => rfl
  | cons x l ih =>
    rw [List.forall_mem_cons] at hφ hK
    have hl : SectorPreserving (plainBranch l) := plainBranch_sectorPreserving l hK.2
    have hinner :
        SectorPreserving (x.2 * (plainBranch l * ρ * (plainBranch l)ᴴ) * x.2ᴴ) :=
      sector_preserving_mul _ _
        (sector_preserving_mul _ _ hK.1
          (sector_preserving_mul _ _ (sector_preserving_mul _ _ hl hρ)
            (sector_preserving_conjTranspose _ hl)))
        (sector_preserving_conjTranspose _ hK.1)
    have hp : phasedBranch (x :: l) = sectorPhase x.1 * x.2 * phasedBranch l := by
      simp only [phasedBranch, List.map_cons, List.prod_cons]
    have hq : plainBranch (x :: l) = x.2 * plainBranch l := by
      simp only [plainBranch, List.map_cons, List.prod_cons]
    calc phasedBranch (x :: l) * ρ * (phasedBranch (x :: l))ᴴ
        = sectorPhase x.1 * (x.2 * (phasedBranch l * ρ * (phasedBranch l)ᴴ) * x.2ᴴ) *
            (sectorPhase x.1)ᴴ := by
          rw [hp]
          simp only [Matrix.conjTranspose_mul, Matrix.mul_assoc]
      _ = sectorPhase x.1 * (x.2 * (plainBranch l * ρ * (plainBranch l)ᴴ) * x.2ᴴ) *
            (sectorPhase x.1)ᴴ := by
          rw [ih hφ.2 hK.2]
      _ = x.2 * (plainBranch l * ρ * (plainBranch l)ᴴ) * x.2ᴴ :=
          sector_phase_invisible x.1 hφ.1 _ hinner
      _ = plainBranch (x :: l) * ρ * (plainBranch (x :: l))ᴴ := by
          rw [hq]
          simp only [Matrix.conjTranspose_mul, Matrix.mul_assoc]

/-- **Outcome probabilities.**  The trace of the branch density, which is the
probability of the recorded branch, is the same with and without the sector
phases. -/
theorem branch_probability_invariant {σ n : Type*} [Fintype σ] [DecidableEq σ] [Fintype n]
    [DecidableEq n] (steps : List ((σ → ℂ) × Matrix (σ × n) (σ × n) ℂ))
    (hφ : ∀ x ∈ steps, ∀ s, x.1 s * star (x.1 s) = 1)
    (hK : ∀ x ∈ steps, SectorPreserving x.2)
    (ρ : Matrix (σ × n) (σ × n) ℂ) (hρ : SectorPreserving ρ) :
    trace (phasedBranch steps * ρ * (phasedBranch steps)ᴴ) =
      trace (plainBranch steps * ρ * (plainBranch steps)ᴴ) := by
  rw [branch_invariant steps hφ hK ρ hρ]

/-- Branch invariance with the phases given by the norm condition
`‖φ s‖ = 1`. -/
theorem branch_invariant_of_norm_one {σ n : Type*} [Fintype σ] [DecidableEq σ] [Fintype n]
    [DecidableEq n] (steps : List ((σ → ℂ) × Matrix (σ × n) (σ × n) ℂ))
    (hφ : ∀ x ∈ steps, ∀ s, ‖x.1 s‖ = 1)
    (hK : ∀ x ∈ steps, SectorPreserving x.2)
    (ρ : Matrix (σ × n) (σ × n) ℂ) (hρ : SectorPreserving ρ) :
    phasedBranch steps * ρ * (phasedBranch steps)ᴴ =
      plainBranch steps * ρ * (plainBranch steps)ᴴ :=
  branch_invariant steps (fun x hx s => unimodular_of_norm_one _ (hφ x hx s)) hK ρ hρ

/-! ## A comparison that is coherent between two sectors -/

/-- The phase assignment `1` on sector `0` and `-1` on sector `1`. -/
def controlPhase : Fin 2 → ℂ := ![1, -1]

/-- The equal-weight coherent state of two sectors with a one-point internal
index.  Every entry is `1/2`. -/
def controlState : Matrix (Fin 2 × Unit) (Fin 2 × Unit) ℂ := Matrix.of fun _ _ => 1 / 2

/-- A sum over two sectors with a one-point internal index has two terms. -/
theorem sum_two_sector (f : Fin 2 × Unit → ℂ) : ∑ x, f x = f (0, ()) + f (1, ()) := by
  rw [Fintype.sum_prod_type, Fin.sum_univ_two]
  exact congrArg₂ (· + ·) (Fintype.sum_unique _) (Fintype.sum_unique _)

/-- The trace over two sectors with a one-point internal index. -/
theorem trace_two_sector (M : Matrix (Fin 2 × Unit) (Fin 2 × Unit) ℂ) :
    trace M = M (0, ()) (0, ()) + M (1, ()) (1, ()) :=
  sum_two_sector fun x => M x x

/-- An entry of a product over two sectors with a one-point internal index. -/
theorem mul_two_sector (M N : Matrix (Fin 2 × Unit) (Fin 2 × Unit) ℂ) (x y : Fin 2 × Unit) :
    (M * N) x y = M x (0, ()) * N (0, ()) y + M x (1, ()) * N (1, ()) y :=
  Eq.trans Matrix.mul_apply (sum_two_sector fun z => M x z * N z y)

/-- The trace of a product over two sectors with a one-point internal index. -/
theorem trace_mul_two_sector (M N : Matrix (Fin 2 × Unit) (Fin 2 × Unit) ℂ) :
    trace (M * N) =
      M (0, ()) (0, ()) * N (0, ()) (0, ()) + M (0, ()) (1, ()) * N (1, ()) (0, ()) +
        (M (1, ()) (0, ()) * N (0, ()) (1, ()) + M (1, ()) (1, ()) * N (1, ()) (1, ())) := by
  rw [trace_two_sector, mul_two_sector, mul_two_sector]

/-- Entries of the control state after the sector phase. -/
theorem controlState_phased_apply (x y : Fin 2 × Unit) :
    (sectorPhase controlPhase * controlState * (sectorPhase controlPhase)ᴴ :
        Matrix (Fin 2 × Unit) (Fin 2 × Unit) ℂ) x y =
      controlPhase x.1 * (1 / 2) * star (controlPhase y.1) :=
  sectorPhase_conj_apply controlPhase controlState x y

/-- The control state is Hermitian, idempotent and of unit trace.  It is the
pure state of the equal-weight superposition of the two sectors. -/
theorem controlState_pure :
    controlStateᴴ = controlState ∧ controlState * controlState = controlState ∧
      trace controlState = 1 := by
  refine ⟨?_, ?_, ?_⟩
  · ext x y
    rw [Matrix.conjTranspose_apply]
    show star (1 / 2 : ℂ) = 1 / 2
    simp
  · ext x y
    rw [mul_two_sector]
    show (1 / 2 : ℂ) * (1 / 2) + 1 / 2 * (1 / 2) = 1 / 2
    norm_num
  · rw [trace_two_sector]
    show (1 / 2 : ℂ) + 1 / 2 = 1
    norm_num

/-- **A coherent comparison reads the sector phase.**  The phases `1, -1` are
unimodular.  The control state has nonzero entries between the two sectors,
and the sector phase changes it.  The effect equal to the control state has
probability `1` on the control state and probability `0` on the phased
state. -/
theorem coherent_control :
    (∀ s, controlPhase s * star (controlPhase s) = 1) ∧
      ¬ SectorPreserving controlState ∧
      sectorPhase controlPhase * controlState * (sectorPhase controlPhase)ᴴ ≠ controlState ∧
      trace (controlState * controlState) = 1 ∧
      trace (controlState *
        (sectorPhase controlPhase * controlState * (sectorPhase controlPhase)ᴴ)) = 0 := by
  have h0 : controlPhase 0 = 1 := by simp [controlPhase]
  have h1 : controlPhase 1 = -1 := by simp [controlPhase]
  have hS : ∀ x y : Fin 2 × Unit, controlState x y = 1 / 2 := fun _ _ => rfl
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · intro s
    fin_cases s <;> simp [controlPhase]
  · intro h
    have h01 := h 0 () 1 () (by decide)
    simp [controlState] at h01
  · intro h
    have h01 := congrFun (congrFun h (0, ())) (1, ())
    rw [controlState_phased_apply, hS] at h01
    simp only [h0, h1, star_neg, star_one] at h01
    norm_num at h01
  · rw [trace_mul_two_sector]
    simp only [hS]
    norm_num
  · rw [trace_mul_two_sector]
    simp only [hS, controlState_phased_apply, h0, h1, star_neg, star_one]
    norm_num

/-! ## Sorry and axiom audit -/

assert_no_sorry mean_expand
assert_no_sorry p1_equal
assert_no_sorry p1_zero_one
assert_no_sorry p1_one_zero
assert_no_sorry agree_equal
assert_no_sorry agree_zero_one
assert_no_sorry agree_one_zero
assert_no_sorry marginals_uniform
assert_no_sorry ensembles_normalized
assert_no_sorry connected_contrast
assert_no_sorry agreement_shift
assert_no_sorry additive_cancels
assert_no_sorry additive_contrast_zero
assert_no_sorry two_stroke_identity
assert_no_sorry two_stroke_error
assert_no_sorry two_stroke_error_coefficient
assert_no_sorry unimodular_of_norm_one
assert_no_sorry sectorPhase_conj_apply
assert_no_sorry sector_phase_commutes
assert_no_sorry sector_phase_invisible
assert_no_sorry sector_preserving_one
assert_no_sorry sector_preserving_mul
assert_no_sorry sector_preserving_conjTranspose
assert_no_sorry plainBranch_sectorPreserving
assert_no_sorry branch_invariant
assert_no_sorry branch_probability_invariant
assert_no_sorry branch_invariant_of_norm_one
assert_no_sorry sum_two_sector
assert_no_sorry trace_two_sector
assert_no_sorry mul_two_sector
assert_no_sorry trace_mul_two_sector
assert_no_sorry controlState_phased_apply
assert_no_sorry controlState_pure
assert_no_sorry coherent_control

#print axioms mean_expand
#print axioms p1_equal
#print axioms p1_zero_one
#print axioms p1_one_zero
#print axioms agree_equal
#print axioms agree_zero_one
#print axioms agree_one_zero
#print axioms marginals_uniform
#print axioms ensembles_normalized
#print axioms connected_contrast
#print axioms agreement_shift
#print axioms additive_cancels
#print axioms additive_contrast_zero
#print axioms two_stroke_identity
#print axioms two_stroke_error
#print axioms two_stroke_error_coefficient
#print axioms unimodular_of_norm_one
#print axioms sectorPhase_conj_apply
#print axioms sector_phase_commutes
#print axioms sector_phase_invisible
#print axioms sector_preserving_one
#print axioms sector_preserving_mul
#print axioms sector_preserving_conjTranspose
#print axioms plainBranch_sectorPreserving
#print axioms branch_invariant
#print axioms branch_probability_invariant
#print axioms branch_invariant_of_norm_one
#print axioms sum_two_sector
#print axioms trace_two_sector
#print axioms mul_two_sector
#print axioms trace_mul_two_sector
#print axioms controlState_phased_apply
#print axioms controlState_pure
#print axioms coherent_control

end

end OPH.EinsteinBranch.AgreementEnergy
