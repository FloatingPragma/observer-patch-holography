import Mathlib

namespace OPH.MamenasVisser.RetainedWinding

/-- On the positive SWAP branch the turn is the identity. Summing the four
ordered output sectors gives the positive SWAP projector. -/
theorem commute_swap_of_positive_branches {R : Type*} [Ring R]
    (h f a b c d : R) (hf : f = (a + b + c + d) + (a + b + c + d) - 1)
    (ha : h*a = a*h) (hb : h*b = b*h) (hc : h*c = c*h) (hd : h*d = d*h) :
    h*f = f*h := by
  rw [hf]
  simp only [mul_sub, sub_mul, mul_add, add_mul, mul_one, one_mul, ha, hb, hc, hd]

/-- Every word of accessible edge transpositions preserves the effect. -/
theorem commute_edge_word {R : Type*} [Monoid R] (h : R) (word : List R)
    (edges : ∀ e ∈ word, h*e = e*h) : h*word.prod = word.prod*h := by
  induction word with
  | nil => simp
  | cons x xs ih =>
    have hx := edges x (by simp)
    have hs := ih (fun e he => edges e (by simp [he]))
    rw [List.prod_cons, ← mul_assoc, hx, mul_assoc, hs, ← mul_assoc]

/-- The spectral equation on the exterior square gives zero for each
eigenvalue when at least three eigenvectors are available. -/
theorem zero_of_three_pair_sums (a b c : ℝ) (hab : a+b=0) (hbc : b+c=0)
    (hac : a+c=0) : a=0 ∧ b=0 ∧ c=0 := by
  constructor
  · linarith
  constructor <;> linarith

end OPH.MamenasVisser.RetainedWinding
