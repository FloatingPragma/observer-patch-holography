import ObserverPatchHolography.EinsteinBranch.SmallBall

/-! From *independently identified* ball responses to the sign of the
proper-volume variation. Natural units. These are leading-order relations.
The radius-volume expansion is the extra geometric hypothesis. No physical
calibration is inferred from arithmetic. -/
namespace Crossing.Hinge.Ball
open OPH.EinsteinBranch

/-- Minimal route. dS is the bulk variation, dA the area change at fixed
volume, dV the volume change at fixed radius. Z is the curvature change. -/
theorem deficit (G r Z dS dA dV : ℝ)
    (balance : dA = -(4*G)*dS)
    (fixed_volume : dA = -(4*Real.pi*r^4/15)*Z)
    (fixed_radius : dV = -(4*Real.pi*r^5*Z/45)) :
    dV = -(4*G*r/3)*dS := by
  calc
    dV = (r/3)*dA := by rw [fixed_radius, fixed_volume]; ring
    _ = _ := by rw [balance]; ring

theorem contracts (G r Z dS dA dV : ℝ)
    (hG : 0 < G) (hr : 0 < r) (hs : 0 < dS)
    (balance : dA = -(4*G)*dS)
    (fixed_volume : dA = -(4*Real.pi*r^4/15)*Z)
    (fixed_radius : dV = -(4*Real.pi*r^5*Z/45)) :
    dV < 0 := by
  rw [deficit G r Z dS dA dV balance fixed_volume fixed_radius, neg_mul]
  exact neg_neg_of_pos (by positivity)

/-- Same implication as a corollary of the full rest-frame data. -/
theorem from_OPH (P : SmallBallPremises) (dV : ℝ)
    (fixed_radius : dV = -(4*Real.pi*P.ell^5*P.geometryContraction/45)) :
    P.geometryContraction = 8*Real.pi*P.G*P.stressContraction ∧
    dV = -(4*P.G*P.ell/3)*P.deltaBulkEntropy := by
  have h : 4 * P.G ≠ 0 := by have := P.G_pos; positivity
  have balance : P.deltaArea = -(4*P.G)*P.deltaBulkEntropy := by
    have k := (div_eq_iff h).mp (show P.deltaArea / (4*P.G) = -P.deltaBulkEntropy by
      linarith [P.stationarity])
    rw [k]
    ring
  exact ⟨restFrameEinsteinRelation P, deficit _ _ _ _ _ _ balance P.fixedVolumeArea fixed_radius⟩

/-- A finite resolution certificate. The geometric remainder is in volume
units and the balance residual in area units. -/
theorem finite_sign (G r dS dA dV eA eV : ℝ)
    (hr : 0 < r) (a : dA + 4*G*dS ≤ eA)
    (v : dV - (r/3)*dA ≤ eV)
    (margin : eV + (r/3)*eA < (4*G*r/3)*dS) : dV < 0 := by
  have ha := mul_le_mul_of_nonneg_left a (show 0 ≤ r/3 by positivity)
  linarith

#print axioms deficit
#print axioms contracts
#print axioms from_OPH
#print axioms finite_sign
end Crossing.Hinge.Ball
