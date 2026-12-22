import Mathlib

namespace OPH.MamenasVisser.PolarizedFront

/-- Before the first nontrivial booking the two experiments have identical
remote probability laws. The event of hearing a different record lies
inside the set of histories with an active booking. -/
theorem event_bound {Ω : Type*} [Fintype Ω] (p : Ω → ℝ) (active : Finset Ω)
    (hit : Finset Ω) (hn : ∀ w, 0 ≤ p w) (h : hit ⊆ active) :
    ∑ w ∈ hit, p w ≤ ∑ w ∈ active, p w := by
  exact Finset.sum_le_sum_of_subset_of_nonneg h (by intro i hi hn'; exact hn i)

/-- A fixed finite-power original-start response that is quadratically
bounded has no nonzero linear response at the homogeneous preparation. -/
theorem no_linear_response (f : ℝ → ℝ) (C : ℝ) (hC : 0 ≤ C)
    (bound : ∀ x, 0 < x → |f x| ≤ C*x^2) (slope : ℝ) (hs : 0 < slope) :
    ∃ r > 0, ∀ x, 0 < x → x < r → |f x| < slope*x := by
  refine ⟨slope/(C+1), div_pos hs (by linarith), ?_⟩
  intro x hx hr
  have h := (lt_div_iff₀ (by linarith : 0 < C+1)).mp hr
  have h' : C*x < slope := by nlinarith
  exact (bound x hx).trans_lt (by nlinarith [mul_lt_mul_of_pos_right h' hx])

/-- A component unaffected by each selected material service stays
indistinguishable through an arbitrary finite word of such services. -/
theorem component_history {S M E : Type*} (read : S → M) (step : E → S → S)
    (locality : ∀ e a b, read a = read b → read (step e a) = read (step e b))
    (word : List E) (a b : S) (same : read a = read b) :
    read (word.foldl (fun s e => step e s) a) =
    read (word.foldl (fun s e => step e s) b) := by
  induction word generalizing a b with
  | nil => exact same
  | cons e w ih => exact ih _ _ (locality e a b same)

/-- Source conjugation preserves the weights of each paired tape. If the
terminal remote effect also agrees, summing all signs preserves the readout. -/
theorem conjugate_records {ι : Type*} (tapes : Finset ι) (p q r s : ι → ℝ)
    (prob : ∀ t ∈ tapes, p t = q t) (plate : ∀ t ∈ tapes, r t = s t) :
    ∑ t ∈ tapes, p t*r t = ∑ t ∈ tapes, q t*s t := by
  apply Finset.sum_congr rfl
  intro t ht
  rw [prob t ht, plate t ht]

end OPH.MamenasVisser.PolarizedFront
