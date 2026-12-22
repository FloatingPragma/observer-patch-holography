import Geometry.CanonicalLorentzModule
import Mathlib.Tactic

namespace OPH.MamenasVisser.PulseMetric
open OPH.C1Lorentz

/-- The two locally decoded emission-ordinal differences on an unobstructed native wire. -/
theorem pulse_product (t x : ℝ) : (t-x)*(t+x)=t^2-x^2 := by ring

/-- These are the longitudinal intervals of the OPH event module. -/
theorem native_axis_interval (t x : ℝ) :
    lorentzQ (t, ![x,0,0]) = (t-x)*(t+x) := by
  simp [lorentzQ, spatialNormSq, Fin.sum_univ_succ]
  ring

/-- The same two-clock rule used by every receiver closes the rate premise of the boost.
There is no velocity argument in the reader sqrt(U*V). -/
theorem reciprocal_from_local_counts {u v : ℝ} (hu : 0<u) (hv : 0<v) :
    (Real.sqrt (u*v)/u)*(Real.sqrt (u*v)/v)=1 := by
  have hh := Real.sq_sqrt (mul_nonneg hu.le hv.le)
  field_simp [hu.ne',hv.ne']
  nlinarith

theorem relative_product {a b c d : ℝ} (h1 : a*b=1) (h2 : c*d=1) :
    (c/a)*(d/b)=1 := by
  rw [div_mul_div_comm,h1,h2,div_one]

/-- Exactly additive along any consecutively sampled straight timelike segment. -/
theorem collinear_add {u v s t : ℝ} (hs : 0 ≤ s) (ht : 0 ≤ t) :
    Real.sqrt (((s+t)*u)*((s+t)*v)) =
      Real.sqrt ((s*u)*(s*v))+Real.sqrt ((t*u)*(t*v)) := by
  have expand (a : ℝ) (ha : 0 ≤ a) : Real.sqrt ((a*u)*(a*v))=a*Real.sqrt (u*v) := by
    rw [show (a*u)*(a*v)=a^2*(u*v) by ring, Real.sqrt_mul (sq_nonneg a), Real.sqrt_sq ha]
  rw [expand _ (add_nonneg hs ht),expand _ hs,expand _ ht,add_mul]

/-- Any constant per-epoch scalar phase that also uses the geometric proper duration
on these two Lorentz-related histories would have to vanish. -/
theorem uniform_hand_obstruction {g : ℝ} (same_phase : 8*g=10*g) : g=0 := by linarith

end OPH.MamenasVisser.PulseMetric

