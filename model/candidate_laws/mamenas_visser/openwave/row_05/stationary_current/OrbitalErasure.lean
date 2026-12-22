import Mathlib.Tactic

open scoped ComplexConjugate

namespace OPH.MamenasVisser.OrbitalErasure

/-- A sharp negative contact leaves a common dimer vector. Its unnormalized
density entries agree on the two conjugate orbital coefficients. -/
theorem negative_entries (z vi vj : ℂ) :
    (z * vi) * conj (z * vj) = (conj z * vi) * conj (conj z * vj) := by
  simp only [map_mul, starRingEnd_self_apply]
  ring

/-- One port discards the relative phase between different donor locations. -/
theorem one_port_weights (z : ℂ) (q : ℝ) :
    (Complex.normSq (conj z), q - Complex.normSq (conj z)) =
    (Complex.normSq z, q - Complex.normSq z) := by simp

theorem conjugate_average (a b : ℂ) :
    conj ((a+b)/2) = (conj a + conj b)/2 := by
  have h : conj (2:ℂ) = 2 := by
    rw [show (2:ℂ) = 1+1 by norm_num, map_add, map_one]
  simp only [map_div₀, map_add, h]

/-- Squared trace distance from the Gram sums u, v, w of the two real
quadratures of the unnormalized orbital vector. -/
theorem distance_from_gram (u v w : ℝ) :
    ((u+3*v)/3)^2 - ((u-3*v)/3)^2 - 12*w^2/9 =
    (4/3:ℝ)*(u*v-w^2) := by ring

/-- The observed two-copy purity losses bound accumulated squared currents
on predetermined contacts. Entries at intervening offers may be set to zero. -/
theorem current_budget (n : ℕ) (purity current : ℕ → ℝ) (k : ℝ)
    (step : ∀ i < n, (current i)^2 ≤ k*(purity i-purity (i+1))) :
    ∑ i ∈ Finset.range n, (current i)^2 ≤ k*(purity 0-purity n) := by
  induction n with
  | zero => simp
  | succ n ih =>
    have h := ih (fun i hi => step i (Nat.lt_succ_of_lt hi))
    have last := step n (Nat.lt_succ_self n)
    rw [Finset.sum_range_succ]
    linarith

end OPH.MamenasVisser.OrbitalErasure
