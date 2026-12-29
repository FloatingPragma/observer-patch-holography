import Mathlib.Tactic

namespace OPH.SourceRadar

/-- The two outs and two returns need not follow the same routes.
    Exterior closure is a spatial triangle inequality at stationary stations. -/
theorem length_budget (a b l1 l2 l3 l4 budget : ℝ)
    (leg1 : a ≤ l1) (leg2 : a ≤ l2) (leg3 : b ≤ l3) (leg4 : b ≤ l4)
    (spent : l1 + l2 + l3 + l4 ≤ budget) : 2*(a+b) ≤ budget := by
  linarith

/-- Two sides at one vertex bound the Euclidean area regardless of their angle.
    Budget may include all forwarding waits and any detours. -/
theorem area_budget (a b area budget : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (side_area : 2*area ≤ a*b) (route : 2*(a+b) ≤ budget) :
    32*area ≤ budget^2 := by
  have hr : 0 ≤ 2*(a+b) := by positivity
  have sq := mul_self_le_mul_self hr route
  nlinarith [sq_nonneg (a-b)]

/-- Use the area contrast measured on independent source preparations
    only when their areas belong to the same stationary face. -/
theorem entropy_budget (η A budget s : ℝ) (hη : 0 ≤ η)
    (entropy : s ≤ η*A) (route : 32*A ≤ budget^2) :
    32*s ≤ η*budget^2 := by
  nlinarith [mul_nonneg hη (sub_nonneg.mpr route)]


/-- Six disjoint sets of actual transfers give four out-of-47 and two
out-of-51 distance bounds to the common vertex at 13. -/
theorem six_chain_area (u v area budget : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (side_area : 2*area ≤ u*v) (route : 4*u+2*v ≤ budget) :
    64*area ≤ budget^2 := by
  have sq := mul_self_le_mul_self (show 0 ≤ 4*u+2*v by positivity) route
  nlinarith [sq_nonneg (2*u-v)]

end OPH.SourceRadar
