import Mathlib.Data.Real.Basic
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.Util.AssertNoSorry

/-! Finite checks of an instrument's response to arbitrary scripts.
A letter specifies the intervention and the recorded answer together.
Probabilities are joint, including failure paths. -/

namespace ReciprocalSeam.ReplySpan

noncomputable section

open Matrix

variable {α ι : Type} [Fintype ι] [DecidableEq ι]

/-- Predictive dimension at most the number of indices. Neither coordinates
nor the two factorizations in the comparison need to be observable or equal. -/
def Bounded (ι : Type) [Fintype ι] (p : List α → ℝ) : Prop :=
  ∃ l r : List α → ι → ℝ, ∀ u v, p (u ++ v) = ∑ i, l u i * r v i

/-- The observed table of full script probabilities. -/
def panel (p : List α → ℝ) (U V : ι → List α) : Matrix ι ι ℝ :=
  Matrix.of fun i j => p (U i ++ V j)

/-- A nonsingular block reconstructs every cross-block under the dimension bound. -/
theorem complete {p : List α → ℝ} {U V : ι → List α}
    (dim : Bounded ι p) (det : (panel p U V).det ≠ 0)
    (X Y : ι → List α) :
    panel p X Y = panel p X V * (panel p U V)⁻¹ * panel p U Y := by
  obtain ⟨l, r, fac⟩ := dim
  let L (A : ι → List α) : Matrix ι ι ℝ := Matrix.of fun i j => l (A i) j
  let R (B : ι → List α) : Matrix ι ι ℝ := Matrix.of fun i j => r (B j) i
  have split (A B : ι → List α) : panel p A B = L A * R B := by
    ext i j
    exact fac (A i) (B j)
  have cancel : (R V * (panel p U V)⁻¹) * L U = 1 := by
    rw [mul_eq_one_comm, ← Matrix.mul_assoc, ← split]
    exact Matrix.mul_nonsing_inv _ (isUnit_iff_ne_zero.mpr det)
  rw [split X Y, split X V, split U Y, Matrix.mul_assoc (L X) (R V),
    ← Matrix.mul_assoc _ (L U), Matrix.mul_assoc (L X) _ (L U), cancel, Matrix.mul_one]

/-- Match one table and each single-letter insertion. The two lists must
include the empty script. Every finite script then has the same probability. -/
theorem all_scripts {p q : List α → ℝ} {U V : ι → List α}
    (hp : Bounded ι p) (hq : Bounded ι q)
    (det : (panel p U V).det ≠ 0)
    (base : panel p U V = panel q U V)
    (step : ∀ a : α, panel p (fun i => U i ++ [a]) V =
      panel q (fun i => U i ++ [a]) V)
    (i j : ι) (hu : U i = []) (hv : V j = []) (w : List α) : p w = q w := by
  have det' : (panel q U V).det ≠ 0 := base ▸ det
  have cols : panel p U (fun _ => w) = panel q U (fun _ => w) := by
    induction w with
    | nil =>
        ext k _
        simpa [panel, hv] using congrArg (fun M : Matrix ι ι ℝ => M k j) base
    | cons a v ih =>
        have next := complete hp det (fun k => U k ++ [a]) (fun _ => v)
        rw [step, base, ih, ← complete hq det'] at next
        simpa [panel] using next
  simpa [panel, hu] using congrArg (fun M : Matrix ι ι ℝ => M i j) cols

assert_no_sorry complete
assert_no_sorry all_scripts

end
end ReciprocalSeam.ReplySpan
