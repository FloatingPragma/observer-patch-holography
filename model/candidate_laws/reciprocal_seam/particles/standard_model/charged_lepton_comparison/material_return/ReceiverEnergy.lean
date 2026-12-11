import Mathlib.Analysis.Normed.Algebra.MatrixExponential
import Mathlib.Tactic

namespace ReciprocalSeam.ReceiverEnergy

/-- Reciprocal propagation gives the same amplitude when launch and detection
    vectors are interchanged in the bilinear pairing. Choosing w = conj v
    gives identical diagonal returns of conjugate travelling modes. The matrix
    can be the observed submatrix of propagation through a larger system. -/
theorem reciprocal_return {ι : Type*} [Fintype ι] (v w : ι → ℂ) (M : ι → ι → ℂ)
    (h : ∀ i j, M i j = M j i) :
    (∑ i, ∑ j, w i * M i j * v j) = ∑ i, ∑ j, v i * M i j * w j := by
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i hi
  apply Finset.sum_congr rfl
  intro j hj
  rw [h j i]
  ring

/-- Free Ramsey returns coincide for every elapsed exposure. Zero-padding a
    launch inside a larger chamber leaves the outside propagation in U. -/
theorem stationary_conjugate_return {ι : Type*} [Fintype ι] [DecidableEq ι]
    (H : Matrix ι ι ℂ) (symm : H.IsSymm) (t : ℝ) (v : ι → ℂ) :
    let U := NormedSpace.exp ((-Complex.I * (t:ℂ)) • H)
    (∑ i, ∑ j, star (v i) * U i j * v j) = ∑ i, ∑ j, v i * U i j * star (v j) := by
  exact reciprocal_return v (fun i => star (v i)) _
    (fun i j => ((symm.smul (-Complex.I * (t:ℂ))).exp).apply j i)

/-- A single accepted internal code line gives a real nonnegative cyclic
    return product, since it is the squared norm of a scalar product. -/
theorem scalar_cyclic (a b c : ℂ) :
    (star a*b)*(star b*c)*(star c*a) = star (a*b*c)*(a*b*c) := by
  simp only [star_mul]
  ring

/-- One odd-exchange exposure with neutralized load phase preserves the sum
    of the two active amplitudes. Any spectator adds equally on both sides. -/
theorem contact_sum (a b w : ℂ) :
    ((1+w)*a + (1-w)*b)/2 + ((1-w)*a + (1+w)*b)/2 = a+b := by ring

theorem all_contacts_preserve_sum {V : Type*} (sum : V → ℂ) (steps : List (V → V))
    (preserves : ∀ f ∈ steps, ∀ v, sum (f v) = sum v) (initial : V) :
    sum (steps.foldl (fun v f => f v) initial) = sum initial := by
  induction steps generalizing initial with
  | nil => rfl
  | cons f tail ih =>
    simp only [List.foldl_cons]
    have h := ih (fun g hg => preserves g (by simp [hg])) (f initial)
    rw [h, preserves f (by simp)]

/-- No common energy reference or positive unit can split an equal doublet
    into the positive distinct squares seen in the carried Gram response. -/
theorem doublet_excludes_squares (z s x y : ℝ) (hs : 0 < s) (hx : 0 ≤ x) (hxy : x < y) :
    z + s*x^2 ≠ z + s*y^2 := by
  have h := mul_pos hs (mul_pos (sub_pos.mpr hxy) (show 0 < y+x by linarith))
  nlinarith

def cellLine (a : ℝ) : Prop :=
  a = 0 ∨ a = (5-Real.sqrt 5)/2 ∨ a = 3 ∨ a = (5+Real.sqrt 5)/2

/-- Every ordered triplet of the closed clock lines has span strictly below
    three, for any common zero and positive linear unit. -/
theorem cell_span (a b c : ℝ) (ha : cellLine a) (hb : cellLine b) (hc : cellLine c)
    (hab : a < b) (hbc : b < c) : c-a < 3*(b-a) := by
  have hs := Real.sq_sqrt (show 0 ≤ (5:ℝ) by norm_num)
  have hn := Real.sqrt_nonneg (5:ℝ)
  have h₁ : (2:ℝ) < Real.sqrt 5 := by nlinarith
  have h₂ : Real.sqrt 5 < (9:ℝ)/4 := by nlinarith
  rcases ha with h|h|h|h <;> subst a <;>
    rcases hb with h|h|h|h <;> subst b <;>
    rcases hc with h|h|h|h <;> subst c <;> linarith

theorem affine_span (a b c u s : ℝ) (h : c-a < 3*(b-a)) (hs : 0 < s) :
    (u+s*c)-(u+s*a) < 3*((u+s*b)-(u+s*a)) := by
  have v := mul_pos hs (sub_pos.mpr h)
  linarith only [v]

end ReciprocalSeam.ReceiverEnergy
