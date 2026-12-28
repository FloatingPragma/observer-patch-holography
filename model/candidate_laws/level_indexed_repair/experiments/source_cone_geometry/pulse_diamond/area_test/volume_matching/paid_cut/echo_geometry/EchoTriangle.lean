import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.EchoTriangle

/-- A common effective return time for the two directions, after subtracting
the addressed responder's wait. Each quantity is expressed on its own clock. -/
theorem reciprocal_equation (ka kb tab tba wa wb : ℝ) :
    ka*tab-kb*wb = kb*tba-ka*wa ↔ ka*(tab+wa) = kb*(tba+wb) := by
  constructor <;> intro h <;> linarith only [h]

/-- For positive adjusted clock readings, the three reciprocal edges admit
positive relative rates exactly when the directed products agree. Two edges fix
the calibration up to one common factor; the remaining reverse edge is testable. -/
theorem cycle_iff (ab ba bc cb ca ac : ℝ)
    (pab : 0 < ab) (pba : 0 < ba) (pca : 0 < ca) (pac : 0 < ac) :
    (∃ ka kb kc : ℝ, 0 < ka ∧ 0 < kb ∧ 0 < kc ∧
      ka*ab = kb*ba ∧ kb*bc = kc*cb ∧ kc*ca = ka*ac) ↔
      ab*bc*ca = ba*cb*ac := by
  constructor
  · rintro ⟨a,b,c,ha,hb,hc,hab,hbc,hca⟩
    apply mul_left_cancel₀ (ne_of_gt (mul_pos (mul_pos ha hb) hc))
    calc
      _ = (a*ab)*(b*bc)*(c*ca) := by ring
      _ = (b*ba)*(c*cb)*(a*ac) := by rw [hab, hbc, hca]
      _ = _ := by ring
  · intro h
    refine ⟨ba*ca, ab*ca, ac*ba, mul_pos pba pca, mul_pos pab pca,
      mul_pos pac pba, ?_, ?_, ?_⟩
    · ring
    · calc
        _ = ab*bc*ca := by ring
        _ = ba*cb*ac := h
        _ = _ := by ring
    · ring

/-- The arguments are squared side lengths. When a Euclidean triangle places
one side on its x axis, this polynomial returns sixteen times its area squared. -/
def form (x y z : ℝ) := 2*(x*y+y*z+z*x)-x^2-y^2-z^2

theorem area_squared (base along height : ℝ) :
    form (base^2) (along^2+height^2) ((along-base)^2+height^2)
      = 4*base^2*height^2 := by unfold form; ring

theorem common_scale (s x y z : ℝ) :
    form (s^2*x) (s^2*y) (s^2*z) = s^4*form x y z := by unfold form; ring

end OPH.EchoTriangle
