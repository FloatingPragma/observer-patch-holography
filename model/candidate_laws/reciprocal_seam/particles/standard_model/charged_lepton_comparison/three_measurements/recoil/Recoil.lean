import Mathlib.Tactic

namespace ReciprocalSeam.LeptonRecoil

/-- A packet with measured K(q)/D = 1-cos q at pi/6, pi/3 and pi/2
cannot carry one sharp positive mass shell with momentum proportional to q.
r=R/D, and u absorbs speed and momentum calibration at pi/6. -/
theorem held_impulse (r u : ℝ)
    (first : 2*r*(1-Real.sqrt 3/2)+(1-Real.sqrt 3/2)^2 = u)
    (second : r+1/4 = 4*u) : 2*r+1 ≠ 9*u := by
  intro held
  have hu : u = 1/2 := by linarith
  have hr : r = 7/4 := by linarith
  rw [hu, hr] at first
  have hs := Real.sq_sqrt (show 0 ≤ (3:ℝ) by norm_num)
  have contradiction : Real.sqrt 3 = 19/11 := by nlinarith
  rw [contradiction] at hs
  norm_num at hs

/-- At zero kick, a relative pi plate on the last arm interchanges the two
rank-three recoil coefficients on exactly the same guide. -/
theorem rank_three_plate (p t : ℝ) :
    ((p - t)/3, (p - -t)/3) = ((p+ -t)/3, (p+t)/3) := by
  simp [sub_eq_add_neg]

end ReciprocalSeam.LeptonRecoil
