import Mathlib.LinearAlgebra.Matrix.Kronecker
import Mathlib.Data.Complex.Basic

namespace OPH.MamenasVisser.Nucleons

open Matrix
open scoped Kronecker

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

def applyBranch {n : Type*} [Fintype n] (k x : Matrix n n ℂ) : Matrix n n ℂ :=
  k * x * k.conjTranspose

/-- The unnormalized branch of a product Kraus outcome factors on product
    stocks. The two factors can themselves represent many ports. -/
theorem pair_branch (a x : Matrix ι ι ℂ) (b y : Matrix κ κ ℂ) :
    applyBranch (a ⊗ₖ b) (x ⊗ₖ y) = (applyBranch a x) ⊗ₖ (applyBranch b y) := by
  simp only [applyBranch, conjTranspose_kronecker, ← mul_kronecker_mul]

def follow {n : Type*} [Fintype n] : List (Matrix n n ℂ) → Matrix n n ℂ → Matrix n n ℂ
  | [], x => x
  | a :: tail, x => follow tail (applyBranch a x)

/-- Fix the public transcript, including any adaptive choices. No restriction
    on the resulting finite sequence of local operators is needed. -/
theorem finite_transcript (h : List (Matrix ι ι ℂ × Matrix κ κ ℂ))
    (x : Matrix ι ι ℂ) (y : Matrix κ κ ℂ) :
    follow (h.map (fun ab => ab.1 ⊗ₖ ab.2)) (x ⊗ₖ y) =
      (follow (h.map Prod.fst) x) ⊗ₖ (follow (h.map Prod.snd) y) := by
  induction h generalizing x y with
  | nil => rfl
  | cons pair tail ih => simp only [List.map_cons, follow, pair_branch, ih]

end OPH.MamenasVisser.Nucleons
