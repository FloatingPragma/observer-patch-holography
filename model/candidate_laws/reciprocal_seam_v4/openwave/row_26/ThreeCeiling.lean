import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Two local entropy signs and three endpoint comparisons in three_ceiling.md.
The identities for the derivatives and the angular calibration are inputs.
Run from Lean/ with lake env lean -DwarningAsError=true. -/

namespace ReciprocalSeam.ThreeCeiling
open Set

/-- The tilted reading is the release gradient plus twice the rest reading. -/
theorem projection (a ρ p t d : ℝ) (trace : d = a * (ρ+p) + t) :
    (2+a)*ρ+a*p+t = d + 2*ρ := by linarith

/-- No coverage assumption between sampled sites is inferred from finite data. -/
theorem increasing {u v : ℝ} {F g : ℝ → ℝ}
    (rate : ∀ x ∈ Icc u v, HasDerivAt F (g x) x)
    (sign : ∀ x ∈ Icc u v, 0 ≤ g x) : MonotoneOn F (Icc u v) :=
  monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc u v)
    (HasDerivAt.continuousOn rate)
    (f' := g) (fun x hx => (rate x (interior_subset hx)).hasDerivWithinAt)
    (fun x hx => sign x (interior_subset hx))

/-- Cumulative errors in the two signs can differ on the two intervals. -/
theorem bracket (mu m mv Wu D Wv eml emr ewl ewr : ℝ)
    (ml : mu ≤ m + eml) (mr : m ≤ mv + emr)
    (wl : Wu ≤ D + 4*m + ewl) (wr : D + 4*m ≤ Wv + ewr) :
    Wu - 4*mv - ewl - 4*emr ≤ D ∧ D ≤ Wv - 4*mu + ewr + 4*eml := by
  constructor <;> linarith

/-- x,y are the increments of D+4m and 2m from Inner to the trial radius.
The endpoint increment of D+6m is A. The e's bound integrated violations. -/
theorem one_gap (x y A euL euR e0L e0R : ℝ)
    (lx : -euL ≤ x) (ly : -e0L ≤ y)
    (rx : x + y ≤ A + euR + e0R) :
    -2*A - 3*euL - 2*(euR + e0R) ≤ x - 2*y ∧
    x - 2*y ≤ A + euR + e0R + 3*e0L := by
  constructor <;> linarith

/-- One reversed endpoint comparison forces constancy of both profiles.
Their common value need not be the same across profiles. -/
theorem two_rims {u v T : ℝ} {m D : ℝ → ℝ}
    (mass : MonotoneOn m (Icc u v))
    (tilt : MonotoneOn (fun r => D r + 4*m r) (Icc u v))
    (ends : D v + 6*m v ≤ D u + 6*m u)
    (inner : D u = T) :
    ∀ r ∈ Icc u v, D r = T ∧ m r = m u := by
  intro r hr
  have hu := left_mem_Icc.mpr (hr.1.trans hr.2)
  have hv := right_mem_Icc.mpr (hr.1.trans hr.2)
  have a := mass hu hr hr.1
  have b := mass hr hv hr.2
  have c := tilt hu hr hr.1
  have e := tilt hr hv hr.2
  dsimp only at c e
  constructor <;> linarith

assert_no_sorry projection
assert_no_sorry increasing
assert_no_sorry bracket
assert_no_sorry one_gap
assert_no_sorry two_rims
end ReciprocalSeam.ThreeCeiling
