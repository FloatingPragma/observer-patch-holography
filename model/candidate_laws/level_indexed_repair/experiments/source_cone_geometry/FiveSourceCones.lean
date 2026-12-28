import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace SourceConeGeometry

abbrev Event := ℝ × EuclideanSpace ℝ (Fin 2)

def Before (p q : Event) : Prop := dist p.2 q.2 ≤ q.1 - p.1

private theorem before_trans {a b c : Event} (h : Before a b) (k : Before b c) :
    Before a c := by
  unfold Before at *
  linarith [dist_triangle a.2 b.2 c.2]

private noncomputable def interval (s w : Event) : ℝ := (w.1 - s.1)^2 - dist s.2 w.2 ^ 2

private theorem causal_nonneg {s w : Event} (h : Before s w) : 0 ≤ interval s w := by
  unfold Before at h
  unfold interval
  nlinarith [mul_self_le_mul_self dist_nonneg h]

private theorem missing_neg {s w : Event} (h : ¬ Before s w) (k : ¬ Before w s) :
    interval s w < 0 := by
  unfold Before at h k
  rw [dist_comm] at k
  push Not at h k
  unfold interval
  nlinarith [mul_pos (sub_pos.mpr h) (sub_pos.mpr k)]

private theorem dist_sq (s w : Event) : dist s.2 w.2 ^ 2 =
    (s.2 0 - w.2 0)^2 + (s.2 1 - w.2 1)^2 := by
  simp [EuclideanSpace.dist_sq_eq, Fin.sum_univ_succ, Real.dist_eq]

/-- No five arbitrarily dated sources in Minkowski 2+1 have every possible
past-cone membership pattern at receiving events. Includes all cone boundaries. -/
theorem no_five_sources (s : Fin 5 → Event)
    (readout : ∀ p : Fin 5 → Prop, ∃ w : Event, ∀ i, Before (s i) w ↔ p i) : False := by
  classical
  have incomparable {i j : Fin 5} (hne : i ≠ j) : ¬ Before (s i) (s j) := by
    obtain ⟨w, hw⟩ := readout (· = j)
    intro h
    exact hne ((hw i).1 (before_trans h ((hw j).2 rfl)))
  have signed (p : Fin 5 → Prop) (hp : ∃ k, p k) :
      ∃ w : Event, ∀ i, (p i → 0 ≤ interval (s i) w) ∧ (¬p i → interval (s i) w < 0) := by
    obtain ⟨w, hw⟩ := readout p
    obtain ⟨k, hk⟩ := hp
    refine ⟨w, fun i => ⟨fun hi => causal_nonneg ((hw i).2 hi), ?_⟩⟩
    intro hi
    exact missing_neg (fun h => hi ((hw i).1 h)) (fun h =>
      incomparable (i := k) (j := i) (fun heq => hi (heq ▸ hk)) (before_trans ((hw k).2 hk) h))
  let v (i : Fin 5) : Fin 4 → ℝ := ![1, (s i).1, (s i).2 0, (s i).2 1]
  have dep : ¬ LinearIndependent ℝ v := by
    intro h
    have card := h.fintype_card_le_finrank
    norm_num [Module.finrank_pi] at card
  obtain ⟨a, hz, k, hk⟩ := Fintype.not_linearIndependent_iff.mp dep
  have coordinate (j : Fin 4) : ∑ i, a i * v i j = 0 := by
    simpa [Finset.sum_apply] using congrFun hz j
  have h0 : ∑ i, a i = 0 := by simpa [v] using coordinate 0
  have ht : ∑ i, a i * (s i).1 = 0 := by simpa [v] using coordinate 1
  have hx : ∑ i, a i * (s i).2 0 = 0 := by simpa [v] using coordinate 2
  have hy : ∑ i, a i * (s i).2 1 = 0 := by simpa [v] using coordinate 3
  have hasPos : ∃ i, 0 < a i := by
    by_contra! contra
    exact hk ((Finset.sum_eq_zero_iff_of_nonpos (fun i _ => contra i)).mp h0 k (by simp))
  have hasNeg : ∃ i, a i < 0 := by
    by_contra! contra
    exact hk ((Finset.sum_eq_zero_iff_of_nonneg (fun i _ => contra i)).mp h0 k (by simp))
  obtain ⟨w, hw⟩ := signed _ hasPos
  obtain ⟨z, hz'⟩ := signed _ hasNeg
  let c := w.1^2 - z.1^2 - (w.2 0)^2 + (z.2 0)^2 - (w.2 1)^2 + (z.2 1)^2
  have hsum : ∑ i, a i * (interval (s i) w - interval (s i) z) = 0 := by
    calc
      _ = ∑ i, (a i * c + (a i * (s i).1) * (2*(z.1-w.1)) +
          (a i * (s i).2 0) * (2*(w.2 0-z.2 0)) +
          (a i * (s i).2 1) * (2*(w.2 1-z.2 1))) := by
        apply Finset.sum_congr rfl
        intro i _
        simp only [interval, dist_sq, c]
        ring
      _ = 0 := by simp [Finset.sum_add_distrib, ← Finset.sum_mul, h0, ht, hx, hy]
  have posTerm (i) (h : 0 < a i) :
      0 < a i * (interval (s i) w - interval (s i) z) :=
    mul_pos h (sub_pos.mpr (lt_of_lt_of_le ((hz' i).2 (not_lt_of_ge h.le)) ((hw i).1 h)))
  have nonneg (i) : 0 ≤ a i * (interval (s i) w - interval (s i) z) := by
    rcases lt_trichotomy (a i) 0 with h | h | h
    · exact (mul_pos_of_neg_of_neg h (sub_neg.mpr
        (lt_of_lt_of_le ((hw i).2 (not_lt_of_ge h.le)) ((hz' i).1 h)))).le
    · simp [h]
    · exact (posTerm i h).le
  obtain ⟨j, hj⟩ := hasPos
  have positive := Finset.sum_pos' (fun i _ => nonneg i)
    ⟨j, Finset.mem_univ j, posTerm j hj⟩
  linarith

end SourceConeGeometry
