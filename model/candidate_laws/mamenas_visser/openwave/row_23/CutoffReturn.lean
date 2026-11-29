import Mathlib.Tactic

namespace OPH.MamenasVisser.CutoffReturn

/-- In a reflection channel the calibration is a measurement of the
    core impulse itself. Clearing its retained return gives the vertex. -/
theorem recover_vertex (A b l v : ℂ)
    (response : (A - 1) * (b - l*v) = l*v) (nonempty : l*A ≠ 0) :
    b * (A - 1) / (l*A) = v := by
  apply (div_eq_iff nonempty).2
  linear_combination response

/-- A fixed microscopic phase defect and its scale-matched vertex give
    exactly the same held return for any measured core weight x. -/
theorem fixed_phase_predicts_held (b d l v x : ℂ)
    (match_at_cutoff : (b - (1-l)*d)*v = b*d)
    (retained : b-l*v ≠ 0) (full : b-d ≠ 0) :
    1 + x*v / (b-l*v) = 1 + x*d / (b-d) := by
  have hv : v*(b-d) = d*(b-l*v) := by linear_combination match_at_cutoff
  have quot : v / (b-l*v) = d / (b-d) := (div_eq_div_iff retained full).2 hv
  calc
    1 + x*v / (b-l*v) = 1 + x*(v / (b-l*v)) := by ring
    _ = 1 + x*(d / (b-d)) := by rw [quot]
    _ = 1 + x*d / (b-d) := by ring

/-- A nonzero bare defect forces a different effective coefficient when
    a different weight of its core impulse is retained. -/
theorem equal_vertex_forces_equal_weight (b d l1 l2 v : ℂ)
    (width : b ≠ 0) (defect : d ≠ 0)
    (first : (b-(1-l1)*d)*v = b*d)
    (second : (b-(1-l2)*d)*v = b*d) : l1 = l2 := by
  have nonzero : v ≠ 0 := by
    intro h
    rw [h, mul_zero] at first
    exact (mul_ne_zero width defect) first.symm
  have separate : (l1-l2)*(d*v) = 0 := by linear_combination first - second
  exact sub_eq_zero.mp ((mul_eq_zero.mp separate).resolve_right (mul_ne_zero defect nonzero))

/-- With the full aperture open, a constant phase on the measured core
factors out of every blank-subtracted overlap. The complex weights can
come from different launch and receiver modes, including dark pairs. -/
theorem full_aperture_matrix_element {ι : Type*} [Fintype ι]
    (core : ι → Prop) [DecidablePred core] (overlap : ι → ℂ) (u : ℂ) (n : ℕ) :
    ∑ i, overlap i * (if core i then u^n else 1) - ∑ i, overlap i =
    (u^n - 1) * ∑ i, (if core i then overlap i else 0) := by
  rw [← Finset.sum_sub_distrib, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  by_cases hi : core i
  · simp only [if_pos hi]
    ring
  · simp [hi]

end OPH.MamenasVisser.CutoffReturn
