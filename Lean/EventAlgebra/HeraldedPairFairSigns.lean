import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Real.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Ring

/-!
# Fair signs of a heralded pair

**What is read.** On the supported part of a heralded pair an observer reads three signs
`U`, `V`, `W`, the joint table of two three-valued faces, and the four cells of two signs
with their product mean.

**What is assumed.** For `fair_on_support`: each sign squares to one, the three signs sum to
zero on the support, and the mean `τ` is additive and cyclic, `τ (a * b) = τ (b * a)`. For
`two_faces`: the joint table has total one and is unchanged by a turn of either face at every
fixed reading of the other face. For `fair_cells`: the four cells have total one and both
marginals are fair.

**What follows.** Each of the three signs has mean zero (`fair_on_support`). Every cell of the
joint table is `1/9` (`two_faces`). The four cells are `(1 ± corr)/4`, fixed by the product
mean `corr` (`fair_cells`).
-/

set_option autoImplicit false

namespace EventAlgebra.HeraldedPairFairSigns

section Signs

variable {R : Type*} [Ring R]

/-- Three signs that square to one and sum to zero satisfy `U * V + V * U = -1`. -/
private theorem two_sign_sum (U V W : R) (u : U*U = 1) (v : V*V = 1)
    (w : W*W = 1) (dark : U+V+W = 0) : U*V+V*U = -1 := by
  have negW : U+V = -W := eq_neg_of_add_eq_zero_left dark
  have h : (U+V)*(U+V) = 1 := by rw [negW, neg_mul_neg, w]
  rw [show (U+V)*(U+V) = (U*V+V*U) + U*U + V*V by noncomm_ring, u, v] at h
  have h' : (U*V+V*U) + 1 = 0 := by
    exact add_right_cancel (show ((U*V+V*U)+1)+1 = 0+1 by simpa using h)
  exact eq_neg_of_add_eq_zero_left h'

/-- A cyclic additive mean sends two signs with `U * V + V * U = -1` and `U * U = 1` to
`τ U + 2 * τ V = 0`. -/
private theorem trace_pair (τ : R →+ ℝ) (cyclic : ∀ a b : R, τ (a*b) = τ (b*a))
    (U V : R) (u : U*U = 1) (pair : U*V+V*U = -1) :
    τ U + 2*τ V = 0 := by
  have h : τ (U*(U*V+V*U)) = -τ U := by rw [pair, mul_neg, mul_one, map_neg]
  have first : U*(U*V) = V := by rw [← mul_assoc, u, one_mul]
  have second : τ (U*(V*U)) = τ V := by
    rw [← mul_assoc, cyclic (U*V) U, first]
  rw [mul_add, map_add, first, second] at h
  linarith

/-- Three signs with `U * U = 1`, `V * V = 1`, `W * W = 1` and `U + V + W = 0` have mean zero
under every additive cyclic mean `τ`. -/
theorem fair_on_support (τ : R →+ ℝ) (cyclic : ∀ a b : R, τ (a*b) = τ (b*a))
    (U V W : R) (u : U*U = 1) (v : V*V = 1) (w : W*W = 1)
    (dark : U+V+W = 0) : τ U = 0 ∧ τ V = 0 ∧ τ W = 0 := by
  have pair := two_sign_sum U V W u v w dark
  have m := trace_pair τ cyclic U V u pair
  have n := trace_pair τ cyclic V U v (by rwa [add_comm] at pair)
  have all := congrArg τ dark
  rw [map_add, map_add, map_zero] at all
  exact ⟨by linarith, by linarith, by linarith⟩

end Signs

/-- A function on three cyclic values that is unchanged by one step is constant. -/
private theorem cyclic_three (v : Fin 3 → ℝ) (h : ∀ a, v (a+1) = v a) (i : Fin 3) :
    v i = v 0 := by
  fin_cases i
  · rfl
  · exact h 0
  · exact (h 1).trans (h 0)

/-- A joint table of two three-valued faces with total one that is unchanged by a turn of the
first face and by a turn of the second face, each at every fixed reading of the other, has
every cell equal to `1/9`. -/
theorem two_faces (p : Fin 3 → Fin 3 → ℝ)
    (total : ∑ i, ∑ j, p i j = 1)
    (left : ∀ i j, p (i+1) j = p i j) (right : ∀ i j, p i (j+1) = p i j) :
    ∀ i j, p i j = 1/9 := by
  have same (i j : Fin 3) : p i j = p 0 0 :=
    (cyclic_three (fun a => p a j) (fun a => left a j) i).trans
      (cyclic_three (p 0) (right 0) j)
  have mass : (1 : ℝ) = 9 * p 0 0 := calc
    (1 : ℝ) = ∑ i, ∑ j, p i j := total.symm
    _ = ∑ _i : Fin 3, ∑ _j : Fin 3, p 0 0 := by
      apply Finset.sum_congr rfl
      intro i _
      exact Finset.sum_congr rfl (fun j _ => same i j)
    _ = 9 * p 0 0 := by simp; ring
  intro i j
  rw [same i j]
  linarith

/-- With total one, both marginals equal to `1/2` and product mean `corr`, the four cells of
two signs are `(1 + corr)/4`, `(1 - corr)/4`, `(1 - corr)/4` and `(1 + corr)/4`. -/
theorem fair_cells (pp pm mp mm corr : ℝ) (hTotal : pp + pm + mp + mm = 1)
    (ha : pp + pm = 1 / 2) (hb : pp + mp = 1 / 2) (hc : corr = pp - pm - mp + mm) :
    pp = (1 + corr) / 4 ∧ pm = (1 - corr) / 4 ∧
    mp = (1 - corr) / 4 ∧ mm = (1 + corr) / 4 := by
  exact ⟨by linarith, by linarith, by linarith, by linarith⟩

#print axioms fair_on_support
#print axioms two_faces
#print axioms fair_cells

end EventAlgebra.HeraldedPairFairSigns
