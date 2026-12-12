import Mathlib.Tactic

namespace ReciprocalSeam.SharpRates

variable {Word Flag : Type*} [Fintype Word] [Fintype Flag]

/-- The input and tested output have real coefficients in the same
charge-word convention. Each outgoing flag carries a common complex
amplitude per word, with no transition between distinct sharp words. -/
noncomputable def weight (a b : Word → ℝ) (response : Flag → Word → ℂ) : ℝ :=
  ∑ f, ‖∑ w, (b w : ℂ) * response f w * (a w : ℂ)‖ ^ 2

theorem reciprocal (a b : Word → ℝ) (response : Flag → Word → ℂ) :
    weight a b response = weight b a response := by
  unfold weight
  refine Finset.sum_congr rfl ?_
  intro i _
  have h : ∀ j, (b j : ℂ) * response i j * (a j : ℂ) =
      (a j : ℂ) * response i j * (b j : ℂ) := fun _ => by ring
  simp_rw [h]

theorem no_strict_drop {a b : Word → ℝ} {response : Flag → Word → ℂ}
    (rank : (Word → ℝ) → ℕ)
    (forward : 0 < weight a b response → rank b < rank a)
    (backward : 0 < weight b a response → rank a < rank b) :
    ¬ 0 < weight a b response := by
  intro h
  exact (Nat.lt_asymm (forward h)) (backward (by rw [reciprocal]; exact h))

omit [Fintype Word] in
/-- A common diagonal frequency comparison on an identical sharp support
cannot give different eigenvalues to two real or complex carriers. -/
theorem support_disjoint {u v : Word → ℂ} {rate : Word → ℂ} {x y : ℂ}
    (a : ∀ i, rate i * u i = x * u i) (b : ∀ i, rate i * v i = y * v i)
    (apart : x ≠ y) {i : Word} (hi : u i ≠ 0) : v i = 0 := by
  by_contra hv
  have hx : rate i = x := mul_right_cancel₀ hi (a i)
  have hy : rate i = y := mul_right_cancel₀ hv (b i)
  exact apart (hx.symm.trans hy)

/-- The five-site packet has ten sharp words. The lowering equations
force at least four occupied coefficients per weak doublet. -/
theorem no_three_on_ten (a b c : Finset Word)
    (size : Fintype.card Word = 10)
    (ha : 4 ≤ a.card) (hb : 4 ≤ b.card) (hc : 4 ≤ c.card)
    (hab : Disjoint a b) (hac : Disjoint a c) (hbc : Disjoint b c) : False := by
  classical
  have h := Finset.card_le_univ ((a ∪ b) ∪ c)
  have dis : Disjoint (a ∪ b) c := Disjoint.sup_left hac hbc
  rw [Finset.card_union_of_disjoint dis, Finset.card_union_of_disjoint hab] at h
  omega

/-- For a nonzero coefficient f on {a,b}, left and right sum over words
containing just one of these indices, and neither over the remaining words.
The two lowering rows and their global sum give all three nonzero sums. -/
theorem four_nonempty (f left right neither : ℂ)
    (nz : f ≠ 0) (ha : f + left = 0) (hb : f + right = 0)
    (total : f + left + right + neither = 0) :
    left ≠ 0 ∧ right ≠ 0 ∧ neither ≠ 0 := by
  have l : left = -f := by linear_combination ha
  have r : right = -f := by linear_combination hb
  have n : neither = f := by linear_combination total - ha - hb
  simp [l, r, n, nz]

end ReciprocalSeam.SharpRates
