import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.FreshCharge

/-- Six ordered orthogonal axial pairs fix both traceless local diagonals. -/
theorem paired_diagonals (a b : Fin 3 → ℝ)
    (ha : ∑ i, a i = 0)
    (h : ∀ i j, i ≠ j → a i + b j = 0) :
    ∀ i, a i = 0 ∧ b i = 0 := by
  have h01 := h 0 1 (by decide)
  have h02 := h 0 2 (by decide)
  have h10 := h 1 0 (by decide)
  have h12 := h 1 2 (by decide)
  have h20 := h 2 0 (by decide)
  have h21 := h 2 1 (by decide)
  simp only [Fin.sum_univ_three] at ha
  intro i
  fin_cases i
  · change a 0 = 0 ∧ b 0 = 0
    constructor <;> linarith
  · change a 1 = 0 ∧ b 1 = 0
    constructor <;> linarith
  · change a 2 = 0 ∧ b 2 = 0
    constructor <;> linarith

/-- An orthogonal partner stays fixed while the two signed superpositions
    have opposite contributions from an off-diagonal quadrature. -/
theorem paired_quadrature (sumDiagonal quadrature partner : ℝ)
    (hPlus : (sumDiagonal + 2 * quadrature) / 2 + partner = 0)
    (hMinus : (sumDiagonal - 2 * quadrature) / 2 + partner = 0) :
    quadrature = 0 := by linarith

/-- Positive fair-booking weights cannot hide branch drifts when the
    weighted conjugation fixes the local meter. Here inner is the Hilbert–Schmidt
    overlap with the incoming meter, normSq is its squared norm, and dist
    is the squared norm of each branch's meter drift. -/
theorem positive_average_no_drift {ι : Type*} [Fintype ι]
    (weight inner dist : ι → ℝ) (normSq : ℝ)
    (hw : ∀ n, 0 < weight n) (hSum : ∑ n, weight n = 1)
    (hMean : ∑ n, weight n * inner n = normSq)
    (hDist : ∀ n, dist n = 2 * (normSq - inner n))
    (hNonneg : ∀ n, 0 ≤ dist n) (n : ι) : dist n = 0 := by
  classical
  have hZero : ∑ k, weight k * dist k = 0 := by
    calc
      (∑ k, weight k * dist k)
          = ∑ k, (2 * normSq * weight k - 2 * (weight k * inner k)) := by
              apply Finset.sum_congr rfl
              intro k _
              rw [hDist]
              ring
      _ = 0 := by
        rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum, hSum, hMean]
        ring
  have hLe := Finset.single_le_sum
      (f := fun k => weight k * dist k)
      (fun k _ => mul_nonneg (le_of_lt (hw k)) (hNonneg k))
      (Finset.mem_univ n)
  rw [hZero] at hLe
  by_contra h
  exact (not_lt_of_ge hLe) (mul_pos (hw n) (lt_of_le_of_ne (hNonneg n) (Ne.symm h)))

end OPH.MamenasVisser.FreshCharge
