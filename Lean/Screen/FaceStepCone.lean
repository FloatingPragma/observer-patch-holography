import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic.Linarith

set_option autoImplicit false

open scoped BigOperators Matrix

namespace OPH.FaceStepCone

open Matrix

/-!
# The cone of a local linear step

WHAT IS PROVED.  For a square matrix `L` over any semiring and a distance `d`
on its index set (`d i i = 0` and the triangle inequality), suppose every
nonzero entry of `L` joins indices at distance at most one.  Then every nonzero
entry of `L ^ n` joins indices at distance at most `n` (`support_pow_le`).  A
reading after `n` steps from a kick supported on one source `s` is nonzero only
within distance `n` of `s` (`kick_support_le`): no reading changes outside the
cone of the step.

The proof is an induction on `n` through `(L ^ (n + 1)) i j =
Σ_k (L ^ n) i k * L k j`: a nonzero sum has a nonzero term, and the triangle
inequality adds the two distances.

DECLARED INPUTS.  The step matrix and the distance are supplied.  For the face
step of `AreaWeightedFaceStep` on a complete sphere the distance is the ring
count of the enrolled graph.

WHAT IS NOT PROVED.  The ring offset of a particular sphere, and the statement
that every agreed record lies inside the cone, are certificates of the sphere
runs; the module contains no sphere.  The module
`ObserverPatchHolography.Locality.DependencyCone` treats repair moves; this
module treats the linear step.

Axiom audit.  The module adds no axiom and uses no native decision procedure.
The audit lines at the end of the file show at most `propext`,
`Classical.choice` and `Quot.sound`.
-/

variable {ι R : Type*} [Fintype ι] [DecidableEq ι] [Semiring R]

/-- **Support of a power.**  If every nonzero entry of `L` joins indices at
distance at most one, every nonzero entry of `L ^ n` joins indices at distance
at most `n`. -/
theorem support_pow_le (L : Matrix ι ι R) (d : ι → ι → ℕ)
    (hrefl : ∀ i, d i i = 0) (htri : ∀ i j k, d i k ≤ d i j + d j k)
    (hL : ∀ i j, L i j ≠ 0 → d i j ≤ 1) :
    ∀ (n : ℕ) (i j : ι), (L ^ n) i j ≠ 0 → d i j ≤ n := by
  intro n
  induction n with
  | zero =>
    intro i j hij
    rw [pow_zero] at hij
    by_cases h : i = j
    · subst h
      simp [hrefl]
    · exact absurd (Matrix.one_apply_ne h) hij
  | succ m ih =>
    intro i j hij
    rw [pow_succ, Matrix.mul_apply] at hij
    obtain ⟨k, _, hk⟩ := Finset.exists_ne_zero_of_sum_ne_zero hij
    have h1 := ih i k (left_ne_zero_of_mul hk)
    have h2 := hL k j (right_ne_zero_of_mul hk)
    have h3 := htri i k j
    omega

/-- **Cone of a kick.**  After `n` steps from a field supported on the source
`s`, every nonzero reading lies within distance `n` of `s`. -/
theorem kick_support_le (L : Matrix ι ι R) (d : ι → ι → ℕ)
    (hrefl : ∀ i, d i i = 0) (htri : ∀ i j k, d i k ≤ d i j + d j k)
    (hL : ∀ i j, L i j ≠ 0 → d i j ≤ 1) (x : ι → R) (s : ι)
    (hx : ∀ j, x j ≠ 0 → j = s) (n : ℕ) (i : ι) (hi : ((L ^ n) *ᵥ x) i ≠ 0) :
    d i s ≤ n := by
  simp only [mulVec, dotProduct] at hi
  obtain ⟨j, _, hj⟩ := Finset.exists_ne_zero_of_sum_ne_zero hi
  have hjs := hx j (right_ne_zero_of_mul hj)
  subst hjs
  exact support_pow_le L d hrefl htri hL n i j (left_ne_zero_of_mul hj)

#print axioms OPH.FaceStepCone.support_pow_le
#print axioms OPH.FaceStepCone.kick_support_le

end OPH.FaceStepCone
