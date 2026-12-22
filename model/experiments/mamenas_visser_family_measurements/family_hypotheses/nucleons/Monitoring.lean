import Mathlib

namespace OPH.MamenasVisser.NucleonMonitoring

/-- All first refusals and the final surviving branch sum to the enrolled population. -/
def firstRefusals : List ℝ → ℝ
  | [] => 0
  | p :: ps => (1 - p) + p * firstRefusals ps

theorem firstRefusals_add_pass (ps : List ℝ) : firstRefusals ps + ps.prod = 1 := by
  induction ps with
  | nil => simp [firstRefusals]
  | cons p ps ih =>
    simp only [firstRefusals, List.prod_cons]
    calc
      (1 - p + p * firstRefusals ps) + p * ps.prod
          = 1 - p + p * (firstRefusals ps + ps.prod) := by ring
      _ = 1 := by rw [ih]; ring

/-- Each conditional checkpoint can cost at most its rejection probability. -/
theorem pass_floor (ps : List ℝ) (hp : ∀ p ∈ ps, p ∈ Set.Icc (0 : ℝ) 1) :
    1 - (ps.map (fun p => 1 - p)).sum ≤ ps.prod := by
  induction ps with
  | nil => simp
  | cons p ps ih =>
    have h := hp p (by simp)
    have ht : ∀ q ∈ ps, q ∈ Set.Icc (0 : ℝ) 1 := fun q hq => hp q (by simp [hq])
    have hsum : 0 ≤ (ps.map (fun q => 1 - q)).sum :=
      List.sum_nonneg (fun a ha => by
        obtain ⟨q, hq, rfl⟩ := List.mem_map.mp ha
        exact sub_nonneg.mpr (ht q hq).2)
    have htail := mul_le_mul_of_nonneg_left (ih ht) h.1
    have hx := mul_nonneg (sub_nonneg.mpr h.2) hsum
    simp only [List.map_cons, List.sum_cons, List.prod_cons]
    nlinarith

/-- The two-route polarimeter sees a connected determinant phase with visibility f. -/
theorem compact_response (f t : ℝ) :
    ((1 - (f : ℂ)) + (f : ℂ) * (↑(Real.cos t) + ↑(Real.sin t) * Complex.I)).im =
       f * Real.sin t := by
  simp only [Complex.add_im, Complex.sub_im, Complex.one_im, Complex.ofReal_im,
    Complex.ofReal_re, Complex.mul_im, Complex.I_im, Complex.I_re]
  ring

end OPH.MamenasVisser.NucleonMonitoring

