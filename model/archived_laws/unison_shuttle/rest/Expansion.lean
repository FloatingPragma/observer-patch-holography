import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.Card
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Util.AssertNoSorry

/-! A spatially flat homogeneous diagnostic on 80 apertures per cut.
R is the area integral of mean null Ricci contraction. Its relation
to the source and to d = -dH/dτ are independent physical hypotheses. -/

namespace Shuttle.Expansion

/-- If the null Ricci contraction is 2d over the aperture, nonnegative
integral and positive area imply d ≥ 0. -/
theorem cap (a A R d : ℝ) (area : 0 < a) (bound : a ≤ A)
    (sign : 0 ≤ R) (flat : R = 2*d*a) : 0 ≤ d ∧ R ≤ 2*d*A := by
  have hd : 0 ≤ 2*d := (nonneg_of_mul_nonneg_left (by rwa [← flat]) area)
  exact ⟨by linarith, flat.le.trans (mul_le_mul_of_nonneg_left bound hd)⟩

/-- Convert the aperture lower bound to the normalized cut statistic. -/
theorem scale (κ e A B L N F S : ℝ) (area : 0 < A) (norm : 0 < B) (size : 0 < N)
    (definition : F = L^2 / (B*N))
    (aperture : (4*κ/3) * ((e*L)^2 / (2*A*B)) ≤ S) :
    (2*κ*e^2 / (3*A)) * N * F ≤ S := by
  apply le_trans _ aperture
  rw [definition]
  apply le_of_eq
  field_simp
  ring

variable {T : Type*}

/-- F is a lower limit on the cut mean of the sum of squared detector
fluxes over homes. Weights across the chosen cuts are equal. -/
theorem mean (cuts : Finset T) (d : T → ℝ) (R : T → Fin 80 → ℝ)
    (κ e A F : ℝ) (size : 0 < (cuts.card : ℝ)) (area : 0 < A)
    (upper : ∀ t ∈ cuts, ∀ h, R t h ≤ 2*d t*A)
    (source : (2*κ*e^2 / (3*A)) * cuts.card * F ≤ ∑ t ∈ cuts, ∑ h, R t h) :
    κ*e^2*F / (240*A^2) ≤ (∑ t ∈ cuts, d t) / cuts.card := by
  have single (t : T) (ht : t ∈ cuts) : (∑ h, R t h) ≤ 160*A*d t := by
    have sum := Finset.sum_le_sum (s := Finset.univ) fun h _ => upper t ht h
    simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul,
      Nat.cast_ofNat] at sum
    linarith
  have total := source.trans (Finset.sum_le_sum single)
  rw [← Finset.mul_sum, div_mul_eq_mul_div, div_mul_eq_mul_div] at total
  have h := (div_le_iff₀ (by positivity : 0 < 3*A)).mp total
  rw [div_le_div_iff₀ (by positivity : 0 < 240*A^2) size]
  linarith

/-- Some sampled cut must have strictly negative H derivative. -/
theorem someCut (cuts : Finset T) (d : T → ℝ) (κ e A F : ℝ)
    (coupling : 0 < κ) (unit : 0 < e) (area : 0 < A) (signal : 0 < F)
    (test : κ*e^2*F / (240*A^2) ≤ (∑ t ∈ cuts, d t) / cuts.card) :
    ∃ t ∈ cuts, 0 < d t := by
  by_contra! bad
  have lo : 0 < κ*e^2*F / (240*A^2) := by positivity
  exact (lo.trans_le test).not_ge
    (div_nonpos_of_nonpos_of_nonneg (Finset.sum_nonpos bad) (by positivity))

assert_no_sorry scale
assert_no_sorry cap
assert_no_sorry mean
assert_no_sorry someCut
#print axioms scale
#print axioms cap
#print axioms mean
#print axioms someCut

end Shuttle.Expansion
