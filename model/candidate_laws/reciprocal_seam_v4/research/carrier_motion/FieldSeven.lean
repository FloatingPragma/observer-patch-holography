import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.FieldSeven
open Matrix

/-- A planar detector of degree at most two is linear in
1, x, y, x², xy, y². The same coefficient matrix acts on
arbitrary mixtures via the six expectations of these monomials.
Seven independent reports (including normalization) exclude this. -/
theorem noPlanar (reports inverse : Matrix (Fin 7) (Fin 7) ℝ)
    (verified : reports * inverse = 1)
    (moments : Matrix (Fin 7) (Fin 6) ℝ)
    (instrument : Matrix (Fin 6) (Fin 7) ℝ) :
    reports ≠ moments * instrument := by
  intro h
  have bd : (reports * inverse).rank ≤ 6 := by
    rw [h]
    exact (rank_mul_le_left _ _).trans
      ((rank_mul_le_left _ _).trans moments.rank_le_width)
  rw [verified, rank_one, Fintype.card_fin] at bd
  omega

/-- The pilot basis remains independent through an invertible
matrix of release probabilities. -/
theorem preserve (p q a b : Matrix (Fin 7) (Fin 7) ℝ)
    (pq : p*q = 1) (ab : a*b = 1) : (p*a)*(b*q) = 1 := by
  rw [mul_assoc, ← mul_assoc a b q, ab, one_mul, pq]

/-- Seven independent three-coordinate features interpolate all
the detector readings, including any later linear field question. -/
theorem quadraticFit {ι : Type} (Z R : Matrix (Fin 7) (Fin 7) ℝ)
    (inv : Z * R = 1) (Y : Matrix (Fin 7) ι ℝ) :
    Z * (R * Y) = Y := by rw [← Matrix.mul_assoc, inv, Matrix.one_mul]

/-- If both a coordinate and its square obey the same midpoint
relation, the endpoints coincide. -/
theorem middle (b c d : ℝ) (first : b+d=2*c)
    (second : b^2+d^2=2*c^2) : b=d := by
  have hd : d=2*c-b := by linarith
  rw [hd] at second ⊢
  nlinarith [sq_nonneg (b-c)]

theorem five (s h : ℝ) :
    (h*(2-s) + s*h) = 2*h := by ring

assert_no_sorry noPlanar
assert_no_sorry preserve
assert_no_sorry quadraticFit
assert_no_sorry middle
assert_no_sorry five
end ReciprocalSeamV4.FieldSeven
