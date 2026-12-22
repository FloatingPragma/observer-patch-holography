import Mathlib.Algebra.Group.Prod
import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Group

namespace OPH.MamenasVisser.XWholeSpatialTurn

/-- A pair of commuting vector half turns has a positive closed
commutator on the whole carrier. -/
theorem closed_vector_commutator {G : Type*} [Group G] (a b : G)
    (commute : a * b = b * a) :
    a * b * a⁻¹ * b⁻¹ = 1 := by
  rw [commute]
  group

/-- In a supplied spinor calibration the lifts commute up to the
central deck sign. The coherent commutator records that sign. -/
theorem signed_spinor_commutator {G : Type*} [Group G] (a b deck : G)
    (lift : a * b = deck * (b * a)) :
    a * b * a⁻¹ * b⁻¹ = deck := by
  rw [lift]
  group

/-- A scalar phase per generator can change a single loop's phase.
Its contribution to the commutator cancels. -/
theorem scalar_phase_cancels {P G : Type*} [CommGroup P] [Group G]
    (p q : P) (a b : G) :
    (p, a) * (q, b) * (p, a)⁻¹ * (q, b)⁻¹ = (1, a * b * a⁻¹ * b⁻¹) := by
  apply Prod.ext
  · simp only [Prod.fst_mul, Prod.fst_inv]
    exact closed_vector_commutator p q (mul_comm p q)
  · rfl

/-- When all measured tensor factors return with positive phase, a
closed field record cannot create a deck sign on the coherent read. -/
theorem positive_complete_overlap (material electric magnetic : ℂ)
    (hm : material = 1) (he : electric = 1) (hb : magnetic = 1) :
    material * electric * magnetic = 1 := by
  simp [hm, he, hb]

end OPH.MamenasVisser.XWholeSpatialTurn
