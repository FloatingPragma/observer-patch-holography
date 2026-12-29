import Mathlib.Tactic

namespace OPH.MovingFace

/-- Length units c times the endpoint-frame time. A participant sighted at t
    is reachable from the departure and can reach the return. Moving on its
    own worldline to the midpoint increases its radius by at most |t-L/2|. -/
theorem midpoint_radius (L t atVisit atMid : ℝ)
    (outbound : atVisit ≤ t) (inbound : atVisit ≤ L-t)
    (motion : atMid ≤ atVisit + |t - L/2|) : atMid ≤ L/2 := by
  rcases le_total t (L/2) with h | h
  · rw [abs_of_nonpos (by linarith : t - L/2 ≤ 0)] at motion
    linarith
  · rw [abs_of_nonneg (by linarith : 0 ≤ t - L/2)] at motion
    linarith

/-- At the return epoch allow travel on the landmark's worldline all the
    way from the sighting to that epoch. -/
theorem return_radius (L t atVisit atEnd : ℝ) (outbound : atVisit ≤ t)
    (motion : atEnd ≤ atVisit + (L - t)) : atEnd ≤ L := by linarith

/-- 47 stays at the centre. The two vectors to the other landmarks have
    lengths at most r; their Euclidean triangle has area ≤ u*v/2. -/
theorem centred_area (a u v r : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (ur : u ≤ r) (vr : v ≤ r) (cross : 2*a ≤ u*v) : 2*a ≤ r^2 := by
  calc 2*a ≤ u*v := cross
       _ ≤ r*r := mul_le_mul ur vr hv (le_trans hu ur)
       _ = r^2 := by ring

/-- Sum this identity in each Cartesian coordinate of the three vertices. -/
theorem squared_sides (x y z : ℝ) :
    (x-y)^2 + (y-z)^2 + (z-x)^2 =
    3*(x^2+y^2+z^2) - (x+y+z)^2 := by ring

/-- x,y,z are squared side lengths, and heron is four times the
    Euclidean Gram determinant expressed in those sides. -/
theorem triangle_in_ball (a x y z r : ℝ) (ha : 0 ≤ a)
    (sides : 0 ≤ x+y+z) (ball : x+y+z ≤ 9*r^2)
    (heron : 16*a^2 = 2*(x*y+y*z+z*x) - (x^2+y^2+z^2)) :
    4*a ≤ 3*Real.sqrt 3*r^2 := by
  have h : 48*a^2 ≤ (x+y+z)^2 := by
    nlinarith [sq_nonneg (x-y), sq_nonneg (y-z), sq_nonneg (z-x)]
  have sqbound := mul_self_le_mul_self sides ball
  have root := Real.sq_sqrt (show (0 : ℝ) ≤ 3 by norm_num)
  have nonneg : 0 ≤ 3 * Real.sqrt 3 * r^2 := by positivity
  have prod : (3 * Real.sqrt 3 * r^2)^2 = 27*r^4 := by
    calc (3 * Real.sqrt 3 * r^2)^2 = 9 * (Real.sqrt 3)^2 * r^4 := by ring
         _ = _ := by rw [root]; ring
  apply (mul_self_le_mul_self_iff (mul_nonneg (by norm_num : (0:ℝ) ≤ 4) ha) nonneg).mpr
  nlinarith only [sqbound,h,prod]

end OPH.MovingFace
