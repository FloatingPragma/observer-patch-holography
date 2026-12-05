import Mathlib

namespace OPH.TwoTickProtocol

/-- In the rest frame of the two tips, a causal leg's proper duration
cannot exceed its positive coordinate duration. The caller provides the
flat-frame attachment and a qualified travelling proper clock. -/
theorem leg_le_rest_frame_time (t r : ℝ) (ht : 0 ≤ t) :
    Real.sqrt (t^2 - r^2) ≤ t := by
  exact Real.sqrt_le_iff.mpr ⟨ht, by nlinarith [sq_nonneg r]⟩

/-- On a finite broken causal path, the coordinate increments telescope
to the coincident-position endpoint duration in this frame. -/
theorem route_le_endpoint_time (legs : List (ℝ × ℝ))
    (hfuture : ∀ p ∈ legs, 0 ≤ p.1) :
    (legs.map (fun p => Real.sqrt (p.1^2 - p.2^2))).sum ≤
      (legs.map Prod.fst).sum := by
  induction legs with
  | nil => simp
  | cons p rest ih =>
      have hp : 0 ≤ p.1 := hfuture p (by simp)
      have hr := ih (fun q hq => hfuture q (by simp [hq]))
      simpa using add_le_add (leg_le_rest_frame_time p.1 p.2 hp) hr

/-- A positive second-tick read excludes this particular planar chart
even if the proper clock travelled by a nongeodesic route. -/
theorem planar_never_reaches_second_tick (elapsed readout : ℝ)
    (hroute : elapsed ≤ Real.sqrt (1747/500))
    (hover : readout ≤ elapsed + 1/8) : readout < 2 := by
  have plan : Real.sqrt (1747/500) < (2 : ℝ) - 1/8 := by
    apply (Real.sqrt_lt' (by norm_num : (0:ℝ) < 2-1/8)).mpr
    norm_num
  linarith

/-- For a negative second-tick read to exclude the rank-three chart, the
experiment needs a bound on the proper-duration loss from path choice.
A geodesic gives loss zero. The looser 7/16 guard also suffices. -/
theorem near_geodesic_nonplanar_reaches_second_tick (elapsed readout : ℝ)
    (hroute : Real.sqrt (65679/10000) - 7/16 ≤ elapsed)
    (hunder : elapsed - 1/8 ≤ readout) : 2 < readout := by
  have rank3 : (2 : ℝ) + 1/8 + 7/16 < Real.sqrt (65679/10000) := by
    rw [← Real.sqrt_sq (by norm_num : (0:ℝ) ≤ 2 + 1/8 + 7/16)]
    exact Real.sqrt_lt_sqrt (sq_nonneg _) (by norm_num)
  linarith

/-- Explicit rank-three endpoint rest-frame detour. A transverse shift
of the midpoint by sqrt(33279/40000) produces two positive timelike
legs of 9/10 rather than the full geodesic. A correctly running
proper clock can therefore give a negative bit even in this chart. -/
theorem nonplanar_broken_path_control :
    Real.sqrt ((Real.sqrt (65679/10000)/2)^2 - (Real.sqrt (33279/40000))^2) = 9/10 := by
  have hh : (Real.sqrt (65679/10000)/2)^2 = (65679/40000 : ℝ) := by
    rw [div_pow, Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 65679/10000)]
    norm_num
  rw [hh, Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 33279/40000)]
  norm_num

end OPH.TwoTickProtocol
