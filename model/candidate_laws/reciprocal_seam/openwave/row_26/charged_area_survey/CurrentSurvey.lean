import Mathlib

/- A signed local comparison for any fixed linear optical step. A pulse may
affect the frequency of a registered material exchange by an arbitrary amount. -/
namespace ChargedAreaSurvey

variable {V : Type*} [AddCommGroup V] [Module ℝ V]

/-- The divergence observer reads the moving fraction independently of the
unknown optical propagator and its area weights. -/
theorem cut_reading (P : V →ₗ[ℝ] V) (D : V →ₗ[ℝ] ℝ)
    (preserved : ∀ x, D (P x) = D x) (b l j : V) (closed : D l = 0) (t : ℝ) :
    D (P (b + l + t • j) - P b) = t * D j := by
  simp [preserved, closed]

/-- A parked preparation and a completed exchange calibrate the transfer
column. Subtraction then recovers the optical pulse even for a probe-dependent
fraction t of actual exchanges. -/
theorem remove_transferred_current (P : V →ₗ[ℝ] V)
    (b l j : V) (t : ℝ) :
    P (b + l + t • j) - P b - t • (P (b + j) - P b) = P l := by
  simp only [map_add, map_smul, add_sub_cancel_left]
  abel

end ChargedAreaSurvey
