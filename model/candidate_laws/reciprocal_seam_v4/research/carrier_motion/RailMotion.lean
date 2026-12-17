import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailMotion
open Matrix

/-- A position-only operation leaves the same common polarisation factor on
every history branch. The operator may depend on earlier answers. -/
theorem keep {ι κ R : Type} [Fintype ι] [CommSemiring R]
    (K : ι → ι → R) (a : ι → R) (tag : κ → R) (i : ι) (t : κ) :
    (∑ j, K i j * (a j * tag t)) = (∑ j, K i j * a j) * tag t := by
  rw [Finset.sum_mul]
  simp only [mul_assoc]

def run {ι R : Type} [Fintype ι] [CommSemiring R] :
    List (ι → ι → R) → (ι → R) → ι → R
  | [], a => a
  | K :: ks, a => run ks (fun i => ∑ j, K i j * a j)

/-- Any finite branch, including unnormalised post-selection. -/
theorem lifetime {ι κ R : Type} [Fintype ι] [CommSemiring R]
    (ks : List (ι → ι → R)) (a : ι → R) (tag : κ → R) (t : κ) :
    run ks (fun j => a j * tag t) = fun j => run ks a j * tag t := by
  induction ks generalizing a with
  | nil => rfl
  | cons K ks ih =>
    simp only [run, keep]
    exact ih _

/-- Three consecutive steps see a parallelepiped. Reversing the
transverse sign changes the orientation but preserves its magnitude. -/
theorem volume (u v : ℝ) :
    (2*u) * (v*v - v*0) - (-u) * (0*v - 0*0) = 2*u*v^2 := by ring

/-- The material plane cannot supply an off-plane side with this height. -/
theorem height (x y h r : ℝ) (off : 0 < h)
    (full : r=x^2+y^2+h^2) : x^2+y^2 < r := by
  nlinarith [mul_pos off off]

/-- Two receivers on the same stopped trials recover all sharp-site
counts. The last matrix may consist of arbitrary later tests. -/
theorem recover {α β : Type} (C : Matrix α (Fin 11) ℚ)
    (D B : Matrix (Fin 11) (Fin 11) ℚ) (h : D * B = 1)
    (V : Matrix (Fin 11) β ℚ) :
    (C * D) * (B * V) = C * V := by
  rw [← Matrix.mul_assoc, Matrix.mul_assoc C D, h, Matrix.mul_one]

/-- A smaller real linear report list cannot translate arbitrary
eleven-component data into eleven independent responses. -/
theorem minimum (D B : Matrix (Fin 11) (Fin 11) ℝ)
    (h : D * B = 1) (A : Matrix (Fin 11) (Fin 10) ℝ)
    (F : Matrix (Fin 10) (Fin 11) ℝ) : D ≠ A * F := by
  intro e
  have b : (D * B).rank ≤ 10 := by
    rw [e]
    exact (rank_mul_le_left _ _).trans
      ((rank_mul_le_left _ _).trans A.rank_le_width)
  rw [h,rank_one,Fintype.card_fin] at b
  omega

/-- Matched frames transform the difference of positions over a
common positive duration without using a common clock origin. -/
theorem velocity (x y a b d : ℝ) :
    ((y*a+b)-(x*a+b))/d = (y-x)/d*a := by ring

assert_no_sorry keep
assert_no_sorry lifetime
assert_no_sorry volume
assert_no_sorry height
assert_no_sorry recover
assert_no_sorry minimum
assert_no_sorry velocity
end ReciprocalSeamV4.RailMotion
