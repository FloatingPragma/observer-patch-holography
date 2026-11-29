import DiscreteCoulombGreen

namespace OPH.MamenasVisser.ComparisonGreen

open OPH.DiscreteCoulombGreen

/-- The two unnormalized sharp SWAP branches sum to the equally weighted
original and exchanged input after division by four (S is self-adjoint). -/
theorem swap_branch_sum {A : Type*} [Ring A] (S X : A) :
    (1+S)*X*(1+S) + (1-S)*X*(1-S) = (X + S*X*S) + (X + S*X*S) := by
  noncomm_ring

/-- Both local returned tags read one on the two-mark preparation. A single
marker goes to either slot with probability one half. For arbitrary input
word weights the resulting scalar at either endpoint is the previous mean. -/
theorem measured_pair_mean (p01 p10 p11 : ℝ) :
    p11 + (p10 + p01)/2 = ((p10+p11)+(p01+p11))/2 := by ring

/-- Finite-age steady injection: the integrated divergence counts the input
source once and leaves the final, still-present tag as its return load. -/
theorem finite_injection {M : Type*} [AddCommGroup M] (p f : ℕ → M)
    (step : ∀ n, f n = p n - p (n+1)) (T : ℕ) :
    ∑ n ∈ Finset.range T, f n = p 0 - p T := by
  induction T with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, ih, step]
    abel

/-- On precisely the three nonzero hop radii of the committed 12-port graph
the calculated Green numbers admit one common unit and one common gauge. -/
theorem nonzero_hop (d : Fin 4) (h : d ≠ 0) :
    greenDistanceValue d = 1 / (10 * (d.val : ℚ)) - 4/45 := by
  obtain ⟨_, h₁, h₂, h₃⟩ := greenDistanceValue_display
  fin_cases d
  · exact False.elim (h rfl)
  · change greenDistanceValue 1 = 1 / (10 * (1 : ℚ)) - 4 / 45
    rw [h₁]
    norm_num
  · change greenDistanceValue 2 = 1 / (10 * (2 : ℚ)) - 4 / 45
    rw [h₂]
    norm_num
  · change greenDistanceValue 3 = 1 / (10 * (3 : ℚ)) - 4 / 45
    rw [h₃]
    norm_num

theorem clock_green (p q : Fin 12) (sep : tableDistance p q ≠ 0) :
    greenMatrix p q = 1 / (10 * ((tableDistance p q).val : ℚ)) - 4/45 :=
  (green_single_source p q).trans (nonzero_hop _ sep)

/-- The gravity waiting time observes a direction-even negative sign. The
direction-odd one-marker crossing changes sign upon exchanging its endpoints. -/
theorem waiting_and_directed_crossing (p q : ℝ) :
    (p+q)/2 = (q+p)/2 ∧ (p-q)/2 = -((q-p)/2) := by
  constructor <;> ring

/-- The three measured cuts of an antipodal source/sink on the specified
icosahedral cell each carry one outward unit. The cut multiplicities are
5, 10, 5 in the same table used by the distance reduction. -/
theorem antipodal_unit_flux :
    5 * ((greenDistanceValue 0-greenDistanceValue 3) -
         (greenDistanceValue 1-greenDistanceValue 2)) = 1 ∧
    10 * ((greenDistanceValue 1-greenDistanceValue 2) -
          (greenDistanceValue 2-greenDistanceValue 1)) = 1 ∧
    5 * ((greenDistanceValue 2-greenDistanceValue 1) -
         (greenDistanceValue 3-greenDistanceValue 0)) = 1 := by
  obtain ⟨h₀, h₁, h₂, h₃⟩ := greenDistanceValue_display
  rw [h₀, h₁, h₂, h₃]
  norm_num

end OPH.MamenasVisser.ComparisonGreen
